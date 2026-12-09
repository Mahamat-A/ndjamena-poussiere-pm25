"""Test du vent rappelé vers ERA5 (nudging) sur F2 — 09/12/2026, décision de l'auteur (« lance-la après F2 »).
Règle de réussite écrite AVANT le calcul : bilan_nudging.py (en-tête) et PLAN_SUITE.md (09/12 01h30).
Réutilise enchainer_v3 tel quel (β de l'article, humidité corrigée, carte SEVIRI, gardien de blocage, pas de restarts),
avec une seule différence : bloc &fdda (nudging de grille du vent u, v au-dessus de la couche limite, d01 et d02, guv = 3e-4 ;
gt = gq = 0) et α = α_final du recalage. Dossier : runs_v3/2020-21_poussiere/wrf_nudging.
Attend que la chaîne v3 soit arrêtée après le recalage (arret_apres_recalage.sh) et qu'aucun wrf.exe ne tourne.
  --essai-real DOSSIER : prépare seulement le dossier et lance real.exe (2 processus) pour vérifier les fichiers wrffdda.
"""
import re, subprocess, sys, time
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import enchainer_v3 as e3

FDDA = """ &fdda
 grid_fdda                           = 1,     1,
 gfdda_inname                        = "wrffdda_d<domain>",
 gfdda_interval_m                    = 180,   180,
 gfdda_end_h                         = {h},   {h},
 io_form_gfdda                       = 2,
 fgdt                                = 0,     0,
 if_no_pbl_nudging_uv                = 1,     1,
 if_no_pbl_nudging_t                 = 1,     1,
 if_no_pbl_nudging_q                 = 1,     1,
 if_zfac_uv                          = 0,     0,
 k_zfac_uv                           = 10,    10,
 if_zfac_t                           = 0,     0,
 k_zfac_t                            = 10,    10,
 if_zfac_q                           = 0,     0,
 k_zfac_q                            = 10,    10,
 guv                                 = 0.0003, 0.0003,
 gt                                  = 0.0,   0.0,
 gq                                  = 0.0,   0.0,
 if_ramping                          = 0,
 dtramp_min                          = 60.0,
 grid_sfdda                          = 0,     0,
 /
"""
_preparer = e3.preparer_run


def preparer_nudging(run, met, debut, fin, modele, iofields):
    _preparer(run, met, debut, fin, modele, iofields)
    nl = (run / "namelist.input").read_text()
    h = int(re.search(r"\brun_hours\s*=\s*(\d+)", nl).group(1))
    nl, k = re.subn(r" &fdda\s*\n\s*/\s*\n", FDDA.format(h=h), nl); assert k == 1, "bloc &fdda introuvable"
    (run / "namelist.input").write_text(nl)


e3.preparer_run = preparer_nudging
F = {e3.nom_de(f): f for f in pd.read_csv(e3.RACINE / "fenetres.csv").itertuples()}
f2 = F["2020-21_poussiere"]

if "--essai-real" in sys.argv:
    from datetime import date, timedelta
    run = Path(sys.argv[sys.argv.index("--essai-real") + 1]); run.mkdir(parents=True, exist_ok=True)
    e3.ALPHA = float((e3.RACINE / "synthese/alpha_essai.txt").read_text().split()[0])
    debut, fin = date.fromisoformat(f2.mise_en_route), date.fromisoformat(f2.fin) + timedelta(days=1)
    e3.preparer_run(run, e3.RUNS / "2020-21_poussiere/met_em", debut, fin, e3.MODELE_A, "iofields_A.txt")
    subprocess.run("mpirun -np 2 ./real.exe > real.out 2>&1", shell=True, cwd=run)
    print((run / "rsl.error.0000").read_text(errors="ignore").splitlines()[-1])
    sys.exit(0)

J = e3.JOURNAL
while subprocess.run(["pgrep", "-f", "enchainer_v3.py"], capture_output=True).returncode == 0 or \
        subprocess.run(["pgrep", "-x", "wrf.exe"], capture_output=True).returncode == 0:
    time.sleep(60)
texte = J.read_text()
af = e3.RACINE / "synthese/alpha_final.txt"
if "recalage :" not in texte or not af.exists() or af.stat().st_mtime < time.mktime(time.strptime("2026-12-09", "%Y-%m-%d")):
    e3.log("nudging : PAS LANCÉ — la chaîne v3 n'a pas produit de recalage valable (voir journal)"); sys.exit(1)
e3.ALPHA = float(af.read_text().split()[0])
e3.log(f"=== test nudging F2 démarré ; α_final = {e3.ALPHA:.4g} ; règle : bilan_nudging.py")
if e3.une_fenetre(f2, "_nudging"):
    e3.ef.sh(f"{e3.PY} -W ignore {e3.ICI / 'bilan_nudging.py'}", e3.ICI, str(e3.RUNS / "bilan_nudging.out"))
    e3.log("test nudging : bilan fait ->", e3.RACINE / "synthese/bilan_nudging.md")
else:
    e3.log("test nudging : ARRÊT (voir ci-dessus)")
