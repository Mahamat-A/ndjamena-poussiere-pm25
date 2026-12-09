"""Enchaîne les 10 fenêtres WRF-Chem N'Djamena (../fenetres.csv), dans l'ordre, dès que leur ERA5 est arrivé.

Configuration retenue (01/12/2026) : ERA5, 27/9 km (d01 + d02), couche limite MYNN, poussière AFWA (chem_opt=401, dust_opt=3),
sans rétroaction radiative ni lessivage. Modèles : namelist.wps.modele et namelist.input.modele (copies du test AFWA).

Pour chaque fenêtre, dans ../runs/<saison>_<type>/ :
  1. attendre ../era5/era5_<nom>_pl.grib et _sfc.grib (assemblés par era5_fenetres.py) ;
  2. ungrib + metgrid (geo_em du test, avec argile et sable) ;
  3. real.exe ;
  4. CONTRÔLE DES VALEURS des entrées de la poussière AFWA dans wrfinput (argile, sable, érodabilité, humidité du sol) :
     arrêt si l'argile ou le sable sont nuls (erreur du 01/12) ;
  5. wrf.exe (6 processus, gardien de mémoire), redémarrage écrit chaque jour ;
  6. série horaire à l'ambassade (d02) ; ménage (fichiers intermédiaires, met_em, redémarrages).
Une fenêtre déjà réussie (« SUCCESS » dans rsl) est sautée : relancer le script reprend où il en était.
Journal : ../runs/journal.log.  À lancer détaché :  setsid nohup systemd-inhibit --what=sleep:idle ... &
"""
import glob, re, shutil, subprocess, sys, time
from datetime import date, timedelta
from pathlib import Path

import numpy as np, pandas as pd, netCDF4

ICI = Path(__file__).resolve().parent
RACINE = ICI.parent
ERA5, RUNS = RACINE / "era5", RACINE / "runs"
WPS_EXE = Path.home() / "WRF/WPS"
WRF_RUN = Path.home() / "WRF/WRF-Chem/run"
GEO = Path.home() / "WRF_RUNS/ndjamena_chem_test/wps"          # geo_em avec CLAYFRAC/SANDFRAC (refait le 01/12)
EXTRAIRE = Path.home() / "WRF_RUNS/ndjamena_chem_test/scripts/extraire_serie.py"
PY = str(Path.home() / "mon_env/bin/python")
NP = 6
JOURNAL = RUNS / "journal.log"
# Expérience C (poussière AFWA + combustion DACCIWA2, chem_opt=300), décidée le 01/12/2026 : 4 fenêtres, après toutes les fenêtres A
FENETRES_C = ["2021-22_propre", "2021-22_poussiere", "2023-24_propre", "2023-24_poussiere"]
SANS_WRF = "--sans-wrf" in sys.argv        # essai : tout sauf wrf.exe
CSV = next((Path(a) for a in sys.argv[1:] if a.endswith(".csv")), RACINE / "fenetres.csv")


def log(*m):
    ligne = time.strftime("%F %T ") + " ".join(str(x) for x in m)
    print(ligne, flush=True)
    with JOURNAL.open("a") as f:
        f.write(ligne + "\n")


def sh(cmd, cwd, sortie):
    """Lance une commande, sortie dans un fichier ; renvoie le code de retour."""
    with open(Path(cwd) / sortie, "w") as f:
        return subprocess.run(cmd, cwd=cwd, shell=True, stdout=f, stderr=subprocess.STDOUT).returncode


def reussi(dossier):
    r = Path(dossier) / "rsl.error.0000"
    return r.exists() and "SUCCESS COMPLETE WRF" in r.read_text(errors="ignore")


def namelist_wps(debut, fin, met_em):
    t = (ICI / "namelist.wps.modele").read_text()
    t = re.sub(r"max_dom\s*=\s*\d+", "max_dom = 2", t)
    t = re.sub(r"start_date\s*=.*", f"start_date = '{debut:%Y-%m-%d}_00:00:00','{debut:%Y-%m-%d}_00:00:00',", t)
    t = re.sub(r"end_date\s*=.*", f"end_date   = '{fin:%Y-%m-%d}_00:00:00','{fin:%Y-%m-%d}_00:00:00',", t)
    t = re.sub(r"opt_output_from_metgrid_path\s*=.*", f"opt_output_from_metgrid_path = '{met_em}/',", t)
    return t


def namelist_input(debut, fin, modele="namelist.input.modele"):
    t = (ICI / modele).read_text()
    heures = int((fin - debut).days * 24)
    for cle, val in [("run_days", 0), ("run_hours", heures)]:
        t = re.sub(rf"(\b{cle}\s*=\s*)[^,\n]+", rf"\g<1>{val}", t)
    for pre, d in [("start", debut), ("end", fin)]:
        for champ, v in [("year", d.year), ("month", f"{d.month:02d}"), ("day", f"{d.day:02d}"), ("hour", "00")]:
            t = re.sub(rf"(\b{pre}_{champ}\s*=\s*).*", rf"\g<1>{v}, {v}, {v},", t)
    t = re.sub(r"(\brestart_interval\s*=\s*)\d+", r"\g<1>1440", t)   # un redémarrage par jour (sécurité, 7–8 h de calcul)
    assert "dust_opt                            = 3" in t and "max_dom                             = 2" in t
    return t


def controle_entrees(run):
    """Valeurs des champs utilisés par AFWA, sur les mailles terrestres. Renvoie (texte, ok)."""
    lignes, ok = [], True
    for dom in ("d01", "d02"):
        with netCDF4.Dataset(run / f"wrfinput_{dom}") as d:
            terre = d["LANDMASK"][0] > 0.5
            for v in ["CLAYFRAC", "SANDFRAC", "EROD", "SMOIS"]:
                if v not in d.variables:
                    lignes.append(f"{dom} {v} ABSENT"); ok = ok and v not in ("CLAYFRAC", "SANDFRAC"); continue
                x = d[v][0]
                x = x[0] if x.ndim == 3 and v == "SMOIS" else (x.sum(0) if x.ndim == 3 else x)   # EROD : somme des 3 classes
                x = np.asarray(x)[terre]
                lignes.append(f"{dom} {v:8s} min {x.min():.3f}  médiane {np.median(x):.3f}  max {x.max():.3f}")
                if v in ("CLAYFRAC", "SANDFRAC") and np.median(x) <= 0:
                    ok = False
            # 08/12/2026 : TOUTES les couches d'humidité (la couche 1 seule ne voyait pas les ≤ 0 plus bas ; Noah les remet à 0,2–0,4)
            sm = np.asarray(d["SMOIS"][0]); nb = int(((sm <= 0) & terre[None]).sum())
            lignes.append(f"{dom} SMOIS toutes couches : min {sm[:, terre].min():.4f} ; couches ≤ 0 sur terre : {nb}")
            if nb > 0:
                ok = False
    return "\n".join(lignes), ok


def une_fenetre(f):
    nom = f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}"
    debut, fin = date.fromisoformat(f.mise_en_route), date.fromisoformat(f.fin) + timedelta(days=1)
    dossier = RUNS / nom; wps, met, run = dossier / "wps", dossier / "met_em", dossier / "wrf"
    if reussi(run):
        log(nom, "déjà fait, sauté"); return True
    gribs = [ERA5 / f"era5_{nom}_{c}.grib" for c in ("pl", "sfc")]
    if not all(g.exists() for g in gribs):
        log(nom, "attente de l'ERA5 :", ", ".join(g.name for g in gribs if not g.exists()))
        while not all(g.exists() for g in gribs):
            time.sleep(600)
    log(nom, f"début de la préparation ({debut} → {fin}, {(fin - debut).days} jours)")

    # --- WPS
    for d in (wps, met, run):
        d.mkdir(parents=True, exist_ok=True)
    (wps / "namelist.wps").write_text(namelist_wps(debut, fin, met))
    for dom in ("d01", "d02"):
        lien = wps / f"geo_em.{dom}.nc"
        if not lien.exists():
            lien.symlink_to(GEO / f"geo_em.{dom}.nc")
    if not (wps / "Vtable").exists():
        (wps / "Vtable").symlink_to(WPS_EXE / "ungrib/Variable_Tables/Vtable.ECMWF")
    (wps / "metgrid").mkdir(exist_ok=True)
    if not (wps / "metgrid/METGRID.TBL").exists():
        (wps / "metgrid/METGRID.TBL").symlink_to(WPS_EXE / "metgrid/METGRID.TBL.ARW")
    attendus = int((fin - debut).days * 8 + 1)
    if len(glob.glob(str(met / "met_em.d02.*"))) < attendus:
        for g in glob.glob(str(wps / "GRIBFILE.*")) + glob.glob(str(wps / "FILE:*")):
            Path(g).unlink()
        sh(f"{WPS_EXE}/link_grib.csh {' '.join(map(str, gribs))}", wps, "link_grib.out")
        sh(f"{WPS_EXE}/ungrib.exe", wps, "ungrib.out")
        n = len(glob.glob(str(wps / "FILE:*")))
        if n < attendus:
            log(nom, f"ÉCHEC ungrib : {n} fichiers sur {attendus}"); return False
        sh(f"{WPS_EXE}/metgrid.exe", wps, "metgrid.out")
        n = len(glob.glob(str(met / "met_em.d02.*")))
        if n < attendus:
            log(nom, f"ÉCHEC metgrid : {n} fichiers d02 sur {attendus}"); return False
        for g in glob.glob(str(wps / "FILE:*")):
            Path(g).unlink()
    log(nom, "WPS fait")

    # --- real.exe
    for src in WRF_RUN.iterdir():
        lien = run / src.name
        if src.name != "namelist.input" and not lien.exists() and not src.name.endswith(".exe"):
            lien.symlink_to(src)
    for exe in ("real.exe", "wrf.exe"):
        if not (run / exe).exists():
            (run / exe).symlink_to(WRF_RUN / exe)
    for m in glob.glob(str(met / "met_em.*")):
        lien = run / Path(m).name
        if not lien.exists():
            lien.symlink_to(m)
    (run / "namelist.input").write_text(namelist_input(debut, fin))
    shutil.copy(ICI / "gardien_memoire.sh", run / "gardien_memoire.sh")
    sh(f"mpirun -np {NP} ./real.exe", run, "real.out")
    rsl = (run / "rsl.error.0000").read_text(errors="ignore") if (run / "rsl.error.0000").exists() else ""
    if "SUCCESS COMPLETE REAL" not in rsl:
        log(nom, "ÉCHEC real.exe, voir", run / "rsl.error.0000"); return False
    (run / "rsl_real").mkdir(exist_ok=True)
    for r in glob.glob(str(run / "rsl.*")):
        shutil.move(r, run / "rsl_real" / Path(r).name)

    # --- contrôle des valeurs d'entrée de la poussière
    texte, ok = controle_entrees(run)
    (run / "controle_entrees.txt").write_text(texte + "\n")
    log(nom, "contrôle des entrées AFWA :\n" + texte)
    if not ok:
        log(nom, "ARRÊT : argile ou sable nuls dans wrfinput, rien n'est lancé"); return False

    if SANS_WRF:
        log(nom, "essai à blanc : arrêt avant wrf.exe"); return True
    # --- wrf.exe (jamais deux WRF en même temps : mémoire de 14 Go)
    if subprocess.run(["pgrep", "-x", "wrf.exe"], capture_output=True).returncode == 0:
        log(nom, "un autre wrf.exe tourne (test ?) : attente avant de lancer")
        while subprocess.run(["pgrep", "-x", "wrf.exe"], capture_output=True).returncode == 0:
            time.sleep(300)
    log(nom, "lancement de wrf.exe")
    t0 = time.time()
    with open(run / "wrf.out", "w") as sortie:
        p = subprocess.Popen(["mpirun", "-np", str(NP), "./wrf.exe"], cwd=run, stdout=sortie, stderr=subprocess.STDOUT)
    g = subprocess.Popen(["./gardien_memoire.sh", str(p.pid)], cwd=run, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    p.wait(); g.wait()
    if not reussi(run):
        log(nom, f"ÉCHEC wrf.exe après {(time.time() - t0) / 3600:.1f} h, voir", run / "rsl.error.0000"); return False
    log(nom, f"wrf.exe réussi en {(time.time() - t0) / 3600:.1f} h")

    # --- série à l'ambassade et ménage
    sh(f"{PY} {EXTRAIRE} {run} 2", run, "extraction.out")
    for dom in ("1", "2"):
        sh(f"{PY} {ICI / 'aod_poussiere.py'} {run} {dom}", run, f"aod_d0{dom}.out")   # AOD poussière après coup (Mie)
    # analyse de la fenêtre (ambassade, METAR, CAMS, MODIS) et bilan de toutes les fenêtres faites
    sh(f"{PY} -W ignore {ICI / 'analyse_fenetre.py'} {run} {f.debut} {f.fin} {nom}", run, "analyse.out")
    sh(f"{PY} -W ignore {ICI / 'bilan_fenetres.py'}", RUNS, "bilan.out")
    log(nom, "analyse faite :", run / f"fig_analyse_{nom}.png")
    for r in glob.glob(str(run / "wrfrst_*")):
        Path(r).unlink()
    for m in glob.glob(str(run / "met_em.*")):
        Path(m).unlink()
    if nom not in FENETRES_C:                    # les met_em des fenêtres C servent encore à l'expérience C
        shutil.rmtree(met, ignore_errors=True)
    for g in glob.glob(str(wps / "GRIBFILE.*")):
        Path(g).unlink()
    log(nom, "terminé ; place libre :", shutil.disk_usage(RACINE).free // 10**9, "Go")
    return True


def lancer_wrf(nom, run):
    """wrf.exe sur 6 processus avec gardien de mémoire ; jamais deux WRF en même temps."""
    if subprocess.run(["pgrep", "-x", "wrf.exe"], capture_output=True).returncode == 0:
        log(nom, "un autre wrf.exe tourne : attente avant de lancer")
        while subprocess.run(["pgrep", "-x", "wrf.exe"], capture_output=True).returncode == 0:
            time.sleep(300)
    log(nom, "lancement de wrf.exe")
    t0 = time.time()
    with open(run / "wrf.out", "w") as sortie:
        p = subprocess.Popen(["mpirun", "-np", str(NP), "./wrf.exe"], cwd=run, stdout=sortie, stderr=subprocess.STDOUT)
    g = subprocess.Popen(["./gardien_memoire.sh", str(p.pid)], cwd=run, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    p.wait(); g.wait()
    ok = reussi(run)
    log(nom, ("wrf.exe réussi" if ok else "ÉCHEC wrf.exe") + f" en {(time.time() - t0) / 3600:.1f} h")
    return ok


def controle_emissions(run):
    """Valeurs des émissions DACCIWA2 sur la grille (d02) et à N'Djamena ; ok si non nulles à N'Djamena."""
    lignes, ok = [], True
    for dom in ("d01", "d02"):
        with netCDF4.Dataset(run / f"wrfinput_{dom}") as w:
            la, lo = w["XLAT"][0], w["XLONG"][0]
        j, i = np.unravel_index(((la - 12.1348) ** 2 + (lo - 15.0557) ** 2).argmin(), la.shape)
        for h in ("00z", "12z"):
            with netCDF4.Dataset(run / f"wrfchemi_{h}_{dom}") as e:
                for v in ("E_BC", "E_OC", "E_SO2"):
                    x = e[v][:]; nd = float(x[:, 0, j, i].mean())
                    lignes.append(f"{dom} {h} {v:6s} médiane {float(np.median(x)):.3g} max {float(x.max()):.3g} N'Djamena {nd:.3g}")
                    ok = ok and nd > 0
                titre = e.TITLE
    return "\n".join(lignes + [titre]), ok


def une_fenetre_C(nom):
    """Expérience C sur une fenêtre déjà faite en A : mêmes met_em, chem_opt=300 + émissions DACCIWA2."""
    f = next(x for x in pd.read_csv(RACINE / "fenetres.csv").itertuples()
             if f"{x.saison}_{'poussiere' if x.type.startswith('pous') else 'propre'}" == nom)
    debut, fin = date.fromisoformat(f.mise_en_route), date.fromisoformat(f.fin) + timedelta(days=1)
    dossier = RUNS / nom; met, run = dossier / "met_em", dossier / "wrf_C"
    tag = nom + " [C]"
    if reussi(run):
        log(tag, "déjà fait, sauté"); return True
    attendus = int((fin - debut).days * 8 + 1)
    if len(glob.glob(str(met / "met_em.d02.*"))) < attendus:
        log(tag, "ÉCHEC : met_em absents (la fenêtre A doit être faite avant)"); return False
    run.mkdir(parents=True, exist_ok=True)
    for src in WRF_RUN.iterdir():
        lien = run / src.name
        if src.name != "namelist.input" and not lien.exists() and not src.name.endswith(".exe"):
            lien.symlink_to(src)
    for exe in ("real.exe", "wrf.exe"):
        if not (run / exe).exists():
            (run / exe).symlink_to(WRF_RUN / exe)
    for m in glob.glob(str(met / "met_em.*")):
        lien = run / Path(m).name
        if not lien.exists():
            lien.symlink_to(m)
    nl = namelist_input(debut, fin, "namelist.input.modele_C")
    assert "chem_opt                            = 300" in nl and "io_style_emissions                  = 1" in nl
    (run / "namelist.input").write_text(nl)
    shutil.copy(ICI / "gardien_memoire.sh", run / "gardien_memoire.sh")
    sh(f"mpirun -np {NP} ./real.exe", run, "real.out")
    rsl = (run / "rsl.error.0000").read_text(errors="ignore") if (run / "rsl.error.0000").exists() else ""
    if "SUCCESS COMPLETE REAL" not in rsl:
        log(tag, "ÉCHEC real.exe, voir", run / "rsl.error.0000"); return False
    (run / "rsl_real").mkdir(exist_ok=True)
    for r in glob.glob(str(run / "rsl.*")):
        shutil.move(r, run / "rsl_real" / Path(r).name)
    texte, ok = controle_entrees(run)
    log(tag, "contrôle des entrées AFWA :\n" + texte)
    if not ok:
        log(tag, "ARRÊT : argile ou sable nuls"); return False
    sh(f"{PY} -W ignore {ICI / 'emissions_dacciwa.py'} {run}", run, "emissions.out")
    texte, ok = controle_emissions(run)
    (run / "controle_entrees.txt").write_text(texte + "\n")
    log(tag, "contrôle des émissions :\n" + texte)
    if not ok:
        log(tag, "ARRÊT : émissions nulles à N'Djamena"); return False
    if SANS_WRF:
        log(tag, "essai à blanc : arrêt avant wrf.exe"); return True
    if not lancer_wrf(tag, run):
        return False
    sh(f"{PY} -W ignore {ICI / 'serie_exp_c.py'} {run}", run, "serie_c.out")
    for r in glob.glob(str(run / "wrfrst_*")):
        Path(r).unlink()
    for m in glob.glob(str(run / "met_em.*")):
        Path(m).unlink()
    shutil.rmtree(met, ignore_errors=True)
    log(tag, "terminé ; place libre :", shutil.disk_usage(RACINE).free // 10**9, "Go")
    return True


def main():
    RUNS.mkdir(exist_ok=True)
    fen = pd.read_csv(CSV)
    seule = next((a for a in sys.argv[1:] if not a.startswith("--") and not a.endswith(".csv")), None)        # ex. « 2020-21_propre » pour une seule fenêtre
    log("=== enchaînement démarré,", len(fen), "fenêtres")
    for f in fen.itertuples():
        nom = f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}"
        if seule and nom != seule:
            continue
        if shutil.disk_usage(RACINE).free < 25 * 10**9:
            log("ARRÊT : moins de 25 Go libres"); break
        if not une_fenetre(f):
            log("ARRÊT de l'enchaînement sur", nom); return
    if seule is None or seule.endswith("_C"):
        log("=== expérience C :", ", ".join(FENETRES_C))
        for nom in FENETRES_C:
            if seule and seule != nom + "_C":
                continue
            if not une_fenetre_C(nom):
                log("ARRÊT de l'expérience C sur", nom); return
    log("=== enchaînement fini")


if __name__ == "__main__":
    main()
