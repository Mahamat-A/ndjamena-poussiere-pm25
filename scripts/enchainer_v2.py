"""Relance des 10 fenêtres avec la configuration FIGÉE le 06/12/2026 (voir PLAN_SUITE.md), puis l'expérience C.

Configuration A : namelist.input.modele_final (= test 2 : AFWA, chem_opt=300 sans émissions humaines, dépôt sec, dust_veg=1,
pas d'effet radiatif) + iofields_A.txt (sorties allégées : espèces et diagnostics inutiles retirés).
Configuration C : namelist.input.modele_C_final (+ DACCIWA2), sur 2021-22 propre/poussière et 2023-24 propre/poussière.
Dossier : ../runs_v2/<fenêtre>/{wps,met_em,wrf,wrf_C}. La fenêtre 5 (2022-23 propre) = test 2 déjà calculé : lien vers
../tests/2022-23_propre_A300_veg (pas de nouveau calcul).

Pour chaque fenêtre A :
  1. WPS (ERA5 déjà sur le disque) ; 2. real.exe ; 3. contrôle des VALEURS d'entrée (argile, sable, EROD, humidité) ;
  4. ESSAI DE 6 h + contrôle des PROCESSUS : SUCCESS, dépôt sec > 0, émission > 0, aucune émission là où VEGFRA ≥ 5 %,
     variables utiles présentes et variables retirées absentes (iofields) → sinon ARRÊT de l'enchaînement ;
  5. calcul complet (gardien de mémoire, rsl.out vidés toutes les 3 min) ; 6. série, AOD d01/d02, analyse, BATTERIE (constat) ;
  7. ménage (redémarrages, met_em sauf fenêtres C, rsl.out).
Jamais deux wrf.exe ; arrêt si < 25 Go libres. Relancer = reprise (fenêtre réussie sautée).
Journal : ../runs_v2/journal.log. À lancer détaché sous systemd-inhibit.
"""
import glob, re, shutil, subprocess, sys, time
from datetime import date, timedelta
from pathlib import Path
import numpy as np, pandas as pd, netCDF4

sys.path.insert(0, str(Path(__file__).resolve().parent))
import enchainer_fenetres as ef

ICI = ef.ICI; RACINE = ef.RACINE; RUNS = RACINE / "runs_v2"; JOURNAL = RUNS / "journal.log"
PY, NP = ef.PY, ef.NP
FENETRES_C = ef.FENETRES_C
MODELE_A, MODELE_C = "namelist.input.modele_final", "namelist.input.modele_C_final"
TEST2 = RACINE / "tests/2022-23_propre_A300_veg"
UTILES = ["DUST_1", "DUST_5", "P", "PB", "PH", "PHB", "T", "QVAPOR", "U", "V", "U10", "V10", "T2", "PSFC", "PBLH", "UST",
          "SMOIS", "TOT_EDUST", "TOT_DUST", "DRYDEPVEL", "AFWA_DUSTLOFT", "XLAT", "XLONG", "LANDMASK", "VEGFRA"]
RETIREES = ["so2", "BC1", "P25", "PM2_5_DRY", "VIS_DUST"]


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
    p.wait(); g.wait(); v.wait()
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
            (run / exe).symlink_to(ef.WRF_RUN / exe)
    for m in glob.glob(str(met / "met_em.*")):
        if not (run / Path(m).name).exists():
            (run / Path(m).name).symlink_to(m)
    nl = ef.namelist_input(debut, fin, modele)
    if iofields:
        shutil.copy(ICI / iofields, run / iofields)
        nl = nl.replace("&time_control", f"&time_control\n iofields_filename                   = '{iofields}', '{iofields}', '{iofields}',\n ignore_iofields_warning             = .true.,", 1)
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


def une_fenetre(f):
    nom = nom_de(f); tag = nom
    debut, fin = date.fromisoformat(f.mise_en_route), date.fromisoformat(f.fin) + timedelta(days=1)
    dossier = RUNS / nom
    if nom == "2022-23_propre":                         # = test 2, déjà calculé dans la configuration figée
        if not dossier.exists():
            dossier.symlink_to(TEST2)
        log(tag, "= test 2 (tests/2022-23_propre_A300_veg), pas de nouveau calcul"); return True
    wps, met, run = dossier / "wps", dossier / "met_em", dossier / "wrf"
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
    ef.sh(f"{PY} -W ignore {ICI / 'analyse_fenetre.py'} {run} {f.debut} {f.fin} {nom} --bilan {RUNS / 'bilan_fenetres_v2.csv'}", run, "analyse.out")
    ef.sh(f"{PY} -I -W ignore {ICI / 'batterie_evaluation.py'} {run} {nom} {f.debut} {f.fin}", ICI, str(run / "batterie.out"))
    # 08/12/2026 : critère 8 (pas de compensation fond/épisodes) et critère 9 (part désertique dans la fourchette OBSERVÉE)
    ef.sh(f"{PY} -W ignore {ICI / 'critere_periodes.py'} {run} {nom} {f.debut} {f.fin}", ICI, str(run / "critere8.out"))
    ef.sh(f"{PY} -W ignore {ICI / 'critere_fourchette.py'} {run} {nom} {f.debut} {f.fin}", ICI, str(run / "critere9.out"))
    log(tag, "analyse et batterie faites :", run / "batterie.md")
    for p in glob.glob(str(run / "wrfrst_*")) + glob.glob(str(run / "met_em.*")):
        Path(p).unlink()
    if nom not in FENETRES_C:
        shutil.rmtree(met, ignore_errors=True)
    for p in glob.glob(str(run / "rsl.out.*")):
        open(p, "w").close()
    log(tag, "terminé ; place libre :", shutil.disk_usage(RACINE).free // 10**9, "Go")
    return True


def une_fenetre_C(nom):
    """Expérience C sur une fenêtre A déjà faite : mêmes met_em, configuration C figée + DACCIWA2."""
    f = next(x for x in pd.read_csv(RACINE / "fenetres.csv").itertuples() if nom_de(x) == nom)
    debut, fin = date.fromisoformat(f.mise_en_route), date.fromisoformat(f.fin) + timedelta(days=1)
    dossier = RUNS / nom; met, run = dossier / "met_em", dossier / "wrf_C"; tag = nom + " [C]"
    if ef.reussi(run):
        log(tag, "déjà fait, sauté"); return True
    attendus = int((fin - debut).days * 8 + 1)
    if len(glob.glob(str(met / "met_em.d02.*"))) < attendus:
        log(tag, "ÉCHEC : met_em absents"); return False
    run.mkdir(parents=True, exist_ok=True)
    preparer_run(run, met, debut, fin, MODELE_C, None)
    nl = (run / "namelist.input").read_text()
    assert "emiss_opt                           = 6" in nl and "io_style_emissions                  = 1" in nl
    ef.sh(f"mpirun -np {NP} ./real.exe", run, "real.out")
    if "SUCCESS COMPLETE REAL" not in (run / "rsl.error.0000").read_text(errors="ignore"):
        log(tag, "ÉCHEC real.exe"); return False
    (run / "rsl_real").mkdir(exist_ok=True)
    for r in glob.glob(str(run / "rsl.*")):
        shutil.move(r, run / "rsl_real" / Path(r).name)
    for dom in ("d01", "d02"):                              # 08/12/2026 : humidité du sol ≤ 0 corrigée avant le contrôle
        ef.sh(f"{PY} {ICI / 'corriger_smois.py'} {run / f'wrfinput_{dom}'}", run, f"corriger_smois_{dom}.out")
    texte, ok = ef.controle_entrees(run)
    if not ok:
        log(tag, "ARRÊT : entrées invalides"); return False
    ef.sh(f"{PY} -W ignore {ICI / 'emissions_dacciwa.py'} {run}", run, "emissions.out")
    texte, ok = ef.controle_emissions(run); (run / "controle_entrees.txt").write_text(texte + "\n")
    log(tag, "contrôle des émissions :\n" + texte)
    if not ok:
        log(tag, "ARRÊT : émissions nulles à N'Djamena"); return False
    if not essai_6h(run, tag):
        log(tag, "ARRÊT : essai de 6 h échoué"); return False
    texte, ok = controle_processus(run, tag, retirees=[]); (run / "controle_processus.txt").write_text(texte + "\n")
    log(tag, "contrôle des processus : " + texte)
    if not ok:
        log(tag, "ARRÊT : contrôle des processus non passé"); return False
    if "--sans-calcul" in sys.argv:
        log(tag, "essai à blanc : arrêt avant le calcul complet"); return True
    if not lancer(run, tag):
        return False
    ef.sh(f"{PY} -W ignore {ICI / 'serie_exp_c.py'} {run}", run, "serie_c.out")
    for p in glob.glob(str(run / "wrfrst_*")) + glob.glob(str(run / "met_em.*")):
        Path(p).unlink()
    shutil.rmtree(met, ignore_errors=True)
    for p in glob.glob(str(run / "rsl.out.*")):
        open(p, "w").close()
    log(tag, "terminé ; place libre :", shutil.disk_usage(RACINE).free // 10**9, "Go")
    return True


def main():
    RUNS.mkdir(exist_ok=True)
    seule = next((a for a in sys.argv[1:] if not a.startswith("--")), None)
    log("=== relance v2 démarrée", "(essai à blanc)" if "--sans-calcul" in sys.argv else "")
    for f in pd.read_csv(RACINE / "fenetres.csv").itertuples():
        if seule and nom_de(f) != seule:
            continue
        if shutil.disk_usage(RACINE).free < 25 * 10**9:
            log("ARRÊT : moins de 25 Go libres"); return
        if not une_fenetre(f):
            log("ARRÊT de la relance sur", nom_de(f)); return
    if seule is None and "--sans-C" not in sys.argv:
        for nom in FENETRES_C:
            if shutil.disk_usage(RACINE).free < 25 * 10**9:
                log("ARRÊT : moins de 25 Go libres"); return
            if not une_fenetre_C(nom):
                log("ARRÊT de l'expérience C sur", nom); return
    log("=== relance v2 finie")


if __name__ == "__main__":
    main()
