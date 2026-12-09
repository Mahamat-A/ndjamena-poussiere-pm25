"""Chaîne v3 (08/12/2026) : configuration CORRIGÉE après diagnostic, sur les 4 fenêtres de contrôle seulement (F2, F1, F3, F5).
Différences avec la v2 (configuration figée du 06/12) — voir PLAN_SUITE.md, règles écrites avant les résultats :
  - wrf.exe de ~/WRF/WRF-Chem-beta (β d'AFWA comme dans LeGrand et al. 2019 ; une ligne changée) ;
  - humidité du sol ≤ 0 corrigée (corriger_smois.py) ; EROD × poids SEVIRI (appliquer_erod_seviri.py) ;
  - dust_alpha : α_essai pour F2, puis recalage (calage_alpha.py, MODIS régional hors N'Djamena), α_final pour F1, F3, F5,
    puis F2 refaite avec α_final ;
  - batterie v1 + critères 8 et 9 après chaque fenêtre.
Jamais deux wrf.exe ; arrêt si < 25 Go libres. Journal : ../runs_v3/journal.log. À lancer sous systemd-inhibit.
"""
import glob, re, shutil, subprocess, sys, time
from datetime import date, timedelta
from pathlib import Path
import numpy as np, pandas as pd, netCDF4

sys.path.insert(0, str(Path(__file__).resolve().parent))
import enchainer_fenetres as ef

ICI = ef.ICI; RACINE = ef.RACINE; RUNS = RACINE / "runs_v3"; JOURNAL = RUNS / "journal.log"
PY, NP = ef.PY, ef.NP
FENETRES_C = ef.FENETRES_C
MODELE_A, MODELE_C = "namelist.input.modele_final", "namelist.input.modele_C_final"
BETA = Path.home() / "WRF/WRF-Chem-beta/main"
ALPHA = None
UTILES = ["DUST_1", "DUST_5", "P", "PB", "PH", "PHB", "T", "QVAPOR", "U", "V", "U10", "V10", "T2", "PSFC", "PBLH", "UST",
          "SMOIS", "TOT_EDUST", "TOT_DUST", "DRYDEPVEL", "AFWA_DUSTLOFT", "XLAT", "XLONG", "LANDMASK", "VEGFRA"]
RETIREES = ["so2", "BC1", "P25", "PM2_5_DRY", "VIS_DUST"]


FIGE_S = 30 * 60     # gardien de blocage (08/12/2026)


def log(*m):
    l = time.strftime("%F %T ") + " ".join(str(x) for x in m); print(l, flush=True)
    with JOURNAL.open("a") as f:
        f.write(l + "\n")


def nom_de(f):
    return f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}"


def attendre_wrf_libre(tag):
    if subprocess.run(["pgrep", "-x", "wrf.exe"], capture_output=True).returncode == 0:
        log(tag, "un autre wrf.exe tourne : attente")
        while subprocess.run(["pgrep", "-x", "wrf.exe"], capture_output=True).returncode == 0:
            time.sleep(300)


def lancer(run, tag, heures=None):
    """mpirun wrf.exe (6 processus) avec gardien de mémoire et vidage des rsl.out ; renvoie True si SUCCESS."""
    attendre_wrf_libre(tag)
    t0 = time.time()
    with open(run / "wrf.out", "w") as sortie:
        p = subprocess.Popen(["mpirun", "-np", str(NP), "./wrf.exe"], cwd=run, stdout=sortie, stderr=subprocess.STDOUT)
    g = subprocess.Popen(["./gardien_memoire.sh", str(p.pid)], cwd=run, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    v = subprocess.Popen(["bash", "-c", f"while kill -0 {p.pid} 2>/dev/null; do for f in rsl.out.000*; do : > \"$f\"; done; sleep 180; done"],
                         cwd=run, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    # 08/12/2026 : gardien de blocage. Le 08/12 à 3h45, wrf.exe est resté figé 8 h (écriture du restart d02, 0 appel système).
    # Si rsl.error.0000 ne bouge plus pendant FIGE_S secondes, on arrête mpirun et ses wrf.exe (par PID) et on le note.
    fige = False
    while p.poll() is None:
        time.sleep(60)
        r = run / "rsl.error.0000"
        if p.poll() is None and r.exists() and time.time() - max(r.stat().st_mtime, t0) > FIGE_S:
            fige = True
            log(tag, f"ARRÊT : wrf.exe figé (rsl.error.0000 immobile depuis {FIGE_S // 60} min)")
            enfants = subprocess.run(["pgrep", "-P", str(p.pid)], capture_output=True, text=True).stdout.split()
            p.terminate(); time.sleep(30)
            for e in enfants:
                subprocess.run(["kill", "-9", e], capture_output=True)
            if p.poll() is None:
                p.kill()
            break
    p.wait(); g.wait(); v.wait()
    if fige:
        return False
    ok = ef.reussi(run)
    log(tag, ("réussi" if ok else "ÉCHEC") + f" en {(time.time() - t0) / 3600:.2f} h")
    return ok


def controle_processus(run, tag, retirees=RETIREES):
    """Valeurs de l'essai de 6 h (d01, dernière sortie). Renvoie (texte, ok)."""
    f = sorted(glob.glob(str(run / "essai_6h/wrfout_d01_*")))[0]
    with netCDF4.Dataset(f) as d:
        terre = np.asarray(d["LANDMASK"][0]) > 0.5; vf = np.asarray(d["VEGFRA"][0])
        dep = float(np.median(np.asarray(d["DRYDEPVEL"][-1])[terre])); E = np.asarray(d["TOT_EDUST"][-1])
        veg = vf >= 5
        e_veg = float(E[veg].max()) if veg.any() else 0.0
        manquent = [v for v in UTILES if v not in d.variables]; restent = [v for v in retirees if v in d.variables]
    ok = dep > 0 and E.max() > 0 and e_veg == 0.0 and not manquent and not restent
    t = (f"dépôt médian {dep:.5f} m/s ; émission max {E.max():.3g} kg/m² ; émission max là où VEGFRA ≥ 5 % : {e_veg:.3g} ; "
         f"variables utiles manquantes {manquent or 'aucune'} ; variables retirées encore présentes {restent or 'aucune'}")
    return t, ok


def preparer_run(run, met, debut, fin, modele, iofields):
    for src in ef.WRF_RUN.iterdir():
        lien = run / src.name
        if src.name != "namelist.input" and not lien.exists() and not src.name.endswith(".exe"):
            lien.symlink_to(src)
    for exe in ("real.exe", "wrf.exe"):
        if not (run / exe).exists():
            (run / exe).symlink_to(BETA / exe)                 # v3 : exécutables β de l'article
    for m in glob.glob(str(met / "met_em.*")):
        if not (run / Path(m).name).exists():
            (run / Path(m).name).symlink_to(m)
    nl = ef.namelist_input(debut, fin, modele)
    if iofields:
        shutil.copy(ICI / iofields, run / iofields)
        nl = nl.replace("&time_control", f"&time_control\n iofields_filename                   = '{iofields}', '{iofields}', '{iofields}',\n ignore_iofields_warning             = .true.,", 1)
    # 08/12/2026 : pas de fichiers de reprise (jamais utilisés, effacés à la fin ; leur écriture a figé wrf.exe le 08/12)
    nl, k = re.subn(r"(\brestart_interval\s*=\s*)\d+", r"\g<1>1000000", nl); assert k == 1
    assert ALPHA is not None and ALPHA > 0
    nl = nl.replace(" dust_opt                            = 3,", f" dust_opt                            = 3,\n dust_alpha                          = {ALPHA:.4g},", 1)
    assert "dust_alpha" in nl
    assert "gas_drydep_opt                      = 1" in nl and "dust_veg                            = 1" in nl and "chem_opt                            = 300" in nl
    (run / "namelist.input").write_text(nl)
    shutil.copy(ICI / "gardien_memoire.sh", run / "gardien_memoire.sh")


def essai_6h(run, tag):
    nl = (run / "namelist.input").read_text()
    (run / "namelist.input.complet").write_text(nl)
    (run / "namelist.input").write_text(re.sub(r"(\brun_hours\s*=\s*)\d+", r"\g<1>6", nl))
    ok = lancer(run, tag + " [essai 6 h]")
    (run / "essai_6h").mkdir(exist_ok=True)
    for p in glob.glob(str(run / "rsl.*")) + glob.glob(str(run / "wrfout_d0*")) + [str(run / "wrf.out")]:
        if Path(p).exists():
            shutil.move(p, run / "essai_6h" / Path(p).name)
    for p in glob.glob(str(run / "essai_6h/rsl.out.*")):
        open(p, "w").close()
    (run / "namelist.input").write_text(nl)
    return ok


def une_fenetre(f, suffixe=""):
    nom = nom_de(f); tag = nom + suffixe
    debut, fin = date.fromisoformat(f.mise_en_route), date.fromisoformat(f.fin) + timedelta(days=1)
    dossier = RUNS / nom
    wps, met, run = dossier / "wps", dossier / "met_em", dossier / ("wrf" + suffixe)
    if ef.reussi(run):
        log(tag, "déjà fait, sauté"); return True
    for d in (wps, met, run):
        d.mkdir(parents=True, exist_ok=True)
    gribs = [ef.ERA5 / f"era5_{nom}_{c}.grib" for c in ("pl", "sfc")]
    attendus = int((fin - debut).days * 8 + 1)
    if len(glob.glob(str(met / "met_em.d02.*"))) < attendus:
        (wps / "namelist.wps").write_text(ef.namelist_wps(debut, fin, met))
        for dom in ("d01", "d02"):
            if not (wps / f"geo_em.{dom}.nc").exists():
                (wps / f"geo_em.{dom}.nc").symlink_to(ef.GEO / f"geo_em.{dom}.nc")
        if not (wps / "Vtable").exists():
            (wps / "Vtable").symlink_to(ef.WPS_EXE / "ungrib/Variable_Tables/Vtable.ECMWF")
        (wps / "metgrid").mkdir(exist_ok=True)
        if not (wps / "metgrid/METGRID.TBL").exists():
            (wps / "metgrid/METGRID.TBL").symlink_to(ef.WPS_EXE / "metgrid/METGRID.TBL.ARW")
        for g in glob.glob(str(wps / "GRIBFILE.*")) + glob.glob(str(wps / "FILE:*")):
            Path(g).unlink()
        ef.sh(f"{ef.WPS_EXE}/link_grib.csh {' '.join(map(str, gribs))}", wps, "link_grib.out")
        ef.sh(f"{ef.WPS_EXE}/ungrib.exe", wps, "ungrib.out")
        ef.sh(f"{ef.WPS_EXE}/metgrid.exe", wps, "metgrid.out")
        for g in glob.glob(str(wps / "FILE:*")) + glob.glob(str(wps / "GRIBFILE.*")):
            Path(g).unlink()
    n = len(glob.glob(str(met / "met_em.d02.*")))
    if n < attendus:
        log(tag, f"ÉCHEC WPS : {n}/{attendus} met_em d02"); return False
    log(tag, "WPS fait")
    preparer_run(run, met, debut, fin, MODELE_A, "iofields_A.txt")
    ef.sh(f"mpirun -np {NP} ./real.exe", run, "real.out")
    if "SUCCESS COMPLETE REAL" not in (run / "rsl.error.0000").read_text(errors="ignore"):
        log(tag, "ÉCHEC real.exe"); return False
    (run / "rsl_real").mkdir(exist_ok=True)
    for r in glob.glob(str(run / "rsl.*")):
        shutil.move(r, run / "rsl_real" / Path(r).name)
    for dom in ("d01", "d02"):                              # 08/12/2026 : humidité du sol ≤ 0 corrigée avant le contrôle
        ef.sh(f"{PY} {ICI / 'corriger_smois.py'} {run / f'wrfinput_{dom}'}", run, f"corriger_smois_{dom}.out")
    ef.sh(f"{PY} {ICI / 'appliquer_erod_seviri.py'} {run}", run, "erod_seviri.out")
    log(tag, "EROD × SEVIRI : " + (run / "erod_seviri.out").read_text().strip().replace("\n", " | "))
    texte, ok = ef.controle_entrees(run); (run / "controle_entrees.txt").write_text(texte + "\n")
    log(tag, "contrôle des entrées :\n" + texte)
    if not ok:
        log(tag, "ARRÊT : entrées invalides"); return False
    if not essai_6h(run, tag):
        log(tag, "ARRÊT : l'essai de 6 h a échoué"); return False
    texte, ok = controle_processus(run, tag); (run / "controle_processus.txt").write_text(texte + "\n")
    log(tag, "contrôle des processus : " + texte)
    if not ok:
        log(tag, "ARRÊT : contrôle des processus non passé"); return False
    if "--sans-calcul" in sys.argv:
        log(tag, "essai à blanc : arrêt avant le calcul complet"); return True
    if not lancer(run, tag):
        return False
    ef.sh(f"{PY} {ef.EXTRAIRE} {run} 2", run, "extraction.out")
    for dom in ("1", "2"):
        ef.sh(f"{PY} {ICI / 'aod_poussiere.py'} {run} {dom}", run, f"aod_d0{dom}.out")
    ef.sh(f"{PY} -W ignore {ICI / 'analyse_fenetre.py'} {run} {f.debut} {f.fin} {nom} --bilan {RUNS / 'bilan_fenetres_v3.csv'}", run, "analyse.out")
    ef.sh(f"{PY} -I -W ignore {ICI / 'batterie_evaluation.py'} {run} {nom} {f.debut} {f.fin}", ICI, str(run / "batterie.out"))
    # 08/12/2026 : critère 8 (pas de compensation fond/épisodes) et critère 9 (part désertique dans la fourchette OBSERVÉE)
    ef.sh(f"{PY} -W ignore {ICI / 'critere_periodes.py'} {run} {nom} {f.debut} {f.fin}", ICI, str(run / "critere8.out"))
    ef.sh(f"{PY} -W ignore {ICI / 'critere_fourchette.py'} {run} {nom} {f.debut} {f.fin}", ICI, str(run / "critere9.out"))
    log(tag, "analyse et batterie faites :", run / "batterie.md")
    for p in glob.glob(str(run / "wrfrst_*")) + glob.glob(str(run / "met_em.*")):
        Path(p).unlink()
    # v3 : met_em gardés (F2 refaite avec α_final)
    for p in glob.glob(str(run / "rsl.out.*")):
        open(p, "w").close()
    log(tag, "terminé ; place libre :", shutil.disk_usage(RACINE).free // 10**9, "Go")
    return True


def main():
    global ALPHA
    RUNS.mkdir(exist_ok=True)
    F = {nom_de(f): f for f in pd.read_csv(RACINE / "fenetres.csv").itertuples()}
    ALPHA = float((RACINE / "synthese/alpha_essai.txt").read_text().split()[0])
    log(f"=== chaîne v3 démarrée ; α_essai = {ALPHA:.4g}")
    def place():
        if shutil.disk_usage(RACINE).free < 25 * 10**9:
            log("ARRÊT : moins de 25 Go libres"); return False
        return True
    if not (place() and une_fenetre(F["2020-21_poussiere"])):
        log("ARRÊT sur F2 (α_essai)"); return
    ef.sh(f"{PY} -W ignore {ICI / 'calage_alpha.py'} {RUNS / '2020-21_poussiere/wrf'} {ALPHA}", ICI, str(RUNS / "calage.out"))
    ALPHA = float((RACINE / "synthese/alpha_final.txt").read_text().split()[0])
    log(f"recalage : α_final = {ALPHA:.4g} — " + (RUNS / "calage.out").read_text().strip().splitlines()[-1])
    for nom, suf in (("2020-21_propre", ""), ("2021-22_propre", ""), ("2022-23_propre", ""), ("2020-21_poussiere", "_alpha_final")):
        if not (place() and une_fenetre(F[nom], suf)):
            log("ARRÊT sur", nom + suf); return
    log("=== chaîne v3 finie")


if __name__ == "__main__":
    main()
