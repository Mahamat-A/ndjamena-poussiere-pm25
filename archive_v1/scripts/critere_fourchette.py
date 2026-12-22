"""Critère 9 « part désertique dans la fourchette OBSERVÉE » — adopté par l'auteur le 08/12/2026, AVANT toute simulation corrigée.
Juge indépendant de WRF pour la quantité cherchée elle-même :
  - fourchette observée de la fenêtre (BAM + METAR, sans modèle) : borne basse = part_desertique_observee.py (excédent au-dessus du
    niveau local des jours clairs, les jours de poussière) ; borne haute = borne_haute_observee.py (variante principale :
    clair ≥ 10 km, plancher local = moyenne − 10e centile horaire des jours clairs) ;
  - fourchette WRF : PM2.5 poussière à coupure AÉRODYNAMIQUE = f × DUST_1 (maille d02 de l'ambassade, premier niveau),
    f = 0,57 / 0,72 / 0,97 (pm25_aerodynamique.py), rapporté au PM2.5 mesuré aux mêmes heures ;
  - RÉUSSI si les deux fourchettes se recoupent. Le partage poussière / reste n'est autorisé que si les critères 1 à 9 passent.
  critere_fourchette.py DOSSIER_RUN NOM_ANALYSE DEBUT FIN  ->  DOSSIER_RUN/critere9.md
"""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4

B = Path(__file__).resolve().parents[1]; F = (0.57, 0.72, 0.97); ND = (12.1348, 15.0557)
run, nom, deb, fin = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
rows = []
for f in sorted(glob.glob(str(run / "wrfout_d02_*"))):
    with netCDF4.Dataset(f) as d:
        la, lo = d["XLAT"][0], d["XLONG"][0]; j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape)
        for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
            P = d["P"][k, 0, j, i] + d["PB"][k, 0, j, i]; T = (d["T"][k, 0, j, i] + 300) * (P / 1e5) ** 0.2857
            rho = P / (287.0 * T * (1 + 0.61 * d["QVAPOR"][k, 0, j, i]))
            rows.append({"t": pd.Timestamp(t.replace("_", " "), tz="UTC"), "d1": float(d["DUST_1"][k, 0, j, i] * rho)})
s = pd.DataFrame(rows).drop_duplicates("t").set_index("t")
h = pd.read_csv(run / f"analyse_{nom}.csv", index_col=0, parse_dates=True)
s["obs"] = h.obs_pm25.reindex(s.index)
s = s[(s.index >= pd.Timestamp(deb, tz="UTC")) & (s.index < pd.Timestamp(fin, tz="UTC") + pd.Timedelta(days=1))].dropna()
w = [100 * f * s.d1.sum() / s.obs.sum() for f in F]
lo_ = pd.read_csv(B / "synthese/part_desertique_observee_jours.csv", index_col=0, parse_dates=True)[deb:fin]
hi_ = pd.read_csv(B / "synthese/borne_haute_observee_jours.csv", index_col=0, parse_dates=True)[deb:fin]
o_lo, o_hi = 100 * lo_.desert_large.sum() / lo_.pm.sum(), 100 * hi_.desert_haut.sum() / hi_.pm.sum()
ok = (w[2] >= o_lo) and (w[0] <= o_hi)
pos = "au-dessus" if w[0] > o_hi else ("en dessous" if w[2] < o_lo else ("central dedans" if o_lo <= w[1] <= o_hi else "recoupe par un bord"))
L = [f"# Critère 9 (adopté le 08/12/2026) — {nom} ({deb} → {fin})", "",
     f"- Fourchette observée (BAM + METAR, sans modèle) : {o_lo:.0f} – {o_hi:.0f} %  ({len(lo_)} jours)",
     f"- Fourchette WRF (PM2.5 aérodynamique, bas / central / haut) : {w[0]:.0f} / {w[1]:.0f} / {w[2]:.0f} %  ({len(s)} heures)",
     f"- Position : WRF {pos}", "", f"**Critère 9 : {'RÉUSSI' if ok else 'ÉCHEC'}**"]
(run / "critere9.md").write_text("\n".join(L) + "\n"); print("\n".join(L))
