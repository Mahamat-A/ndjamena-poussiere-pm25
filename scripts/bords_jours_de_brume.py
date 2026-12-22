"""Rapport v2.0, section 6.5 : que donne la poussière entrée par les bords (CAMS EAC4, sans émission dans le domaine) les jours de brume de F2 ? (22/12/2026)
PM2.5 désertique = f x rho.DUST_1 (0,57 / 0,72 / 0,86), mêmes heures que la mesure. Sortie : synthese/bords_jours_de_brume.txt. Not in the repository: WRF-Chem outputs."""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
B = Path(__file__).resolve().parents[1]; ND = (12.1348, 15.0557); R = []
for f in sorted(glob.glob(str(B / "runs_bords/2020-21_poussiere/wrf/wrfout_d02_*"))):
    with netCDF4.Dataset(f) as d:
        la, lo = d["XLAT"][0], d["XLONG"][0]; j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape)
        for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
            p = d["P"][k, 0, j, i] + d["PB"][k, 0, j, i]; T = (d["T"][k, 0, j, i] + 300) * (p / 1e5) ** 0.2857
            R.append((pd.Timestamp(t.replace("_", " ")), float(d["DUST_1"][k, 0, j, i] * p / (287.0 * T * (1 + 0.61 * d["QVAPOR"][k, 0, j, i])))))
w = pd.DataFrame(R, columns=["t", "w"]).drop_duplicates("t").set_index("t").w; s = pd.read_csv(B / "synthese/serie_f2_v3.csv", index_col=0, parse_dates=True)
s["bords"] = w; s = s.dropna(); j = s.resample("D").mean(); g = pd.read_csv(B / "synthese/fourchette_v3_jours.csv", index_col=0, parse_dates=True)["2021-03-18":"2021-03-31"]; L = []
P = g.poussiere.astype(bool)
for n, a, b, z in (("avant la tempête 18-23/03, tous", "2021-03-18", "2021-03-23", P | ~P), ("avant la tempête, jours de poussière", "2021-03-18", "2021-03-23", P), ("tempête 24-30/03", "2021-03-24", "2021-03-30", P | ~P), ("F2", "2021-03-18", "2021-03-31", P | ~P)):
    y = g[z][a:b]; x = j.reindex(y.index); L.append(f"{n} : bords seuls " + " / ".join(f"{f * x.bords.mean():.0f}" for f in (.57, .72, .86)) + f" µg/m³ ; v3 {x.poussiere_v3.mean():.0f} ; observé {y.desert_bas.mean():.0f}-{y.desert_haut.mean():.0f} ; mesure {x.pm25_mesure.mean():.0f}")
L.append("par jour (f = 0,72) : " + ", ".join(f"{t:%d/%m} {0.72 * v:.0f}" for t, v in j.bords.items()))
txt = "\n".join(L); print(txt); (B / "synthese/bords_jours_de_brume.txt").write_text(txt + "\n")
