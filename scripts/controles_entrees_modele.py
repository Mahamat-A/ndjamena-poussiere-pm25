"""Report v2.0.0: checks of the model inputs and of the boundary dust quoted in Sections 5.2, 6.5 and 8 (22/12/2026).
  1) land cells with zero or negative initial soil moisture (Section 5.2, item 3) ;
  2) cells without any emission, vegetation fraction, and emission in the east of the domain, F2, v2 and v3 (Section 6.5) ;
  3) dust from the CAMS boundaries alone, in % of measured PM2.5, F1, F2, F3 (Section 6.5) ;
  4) MODIS AOD over N'Djamena at the satellite passes against the monitor, by window (Section 8).
Output: synthese/controles_entrees_modele.txt. Not in the repository: WRF-Chem inputs and outputs, MODIS images."""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
B = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(B / "scripts")); import analyse_fenetre as af
from criteres_rapport_v2 import obs
ND = (12.1348, 15.0557); H = pd.Timedelta(hours=1); L = ["1) Land cells with a soil layer at or below zero in the initial file (%)"]
RUN = (("F1 v2", "runs_v2/2020-21_propre"), ("F2 v2", "runs_v2/2020-21_poussiere"), ("F3 v2", "runs_v2/2021-22_propre"), ("F5 v2", "tests/2022-23_propre_A300_veg"), ("F2 v3", "runs_v3/2020-21_poussiere"))
for n, r in RUN:
    t = []
    for dom in ("d01", "d02"):
        with netCDF4.Dataset(B / r / "wrf" / f"wrfinput_{dom}") as d: ter = np.asarray(d["LANDMASK"][0]) > 0.5; t.append(f"{dom} {100 * ((np.asarray(d['SMOIS'][0]) <= 0).any(0) & ter).sum() / ter.sum():.1f}")
    L.append(f"   {n} : " + ", ".join(t))
L.append("2) F2, 27 km domain, land cells : no emission in v2 | vegetation fraction >= 5 % | emission 15-23 March, sum over the cells (g/m2), v2 and v3")
E = {}
for v in ("v2", "v3"):
    f = {x[-19:-9]: x for x in sorted(glob.glob(str(B / f"runs_{v}/2020-21_poussiere/wrf/wrfout_d01_2021-03-*")))}
    with netCDF4.Dataset(f["2021-03-15"]) as a, netCDF4.Dataset(f["2021-03-24"]) as b, netCDF4.Dataset(f[max(f)]) as c:
        e0 = np.asarray(a["TOT_EDUST"][0]); E[v] = (np.asarray(b["TOT_EDUST"][0]) - e0, np.asarray(c["TOT_EDUST"][-1]) - e0); la, lo, V, ter = np.asarray(a["XLAT"][0]), np.asarray(a["XLONG"][0]), np.asarray(a["VEGFRA"][0]), np.asarray(a["LANDMASK"][0]) > 0.5
for n, (p, q, x, y) in {"Ouaddai (12.5-15 N, 20-23 E)": (12.5, 15, 20, 23), "Batha (13-16 N, 17-20 E)": (13, 16, 17, 20), "Ennedi (16-19 N, 21-24 E)": (16, 19, 21, 24), "east (12.5-20 N, 20-24 E)": (12.5, 20, 20, 24), "Bodele (16-17.8 N, 16.5-19 E)": (16, 17.8, 16.5, 19)}.items():
    m = ter & (la >= p) & (la <= q) & (lo >= x) & (lo <= y); L.append(f"   {n:<30s} {100 * (E['v2'][1][m] <= 0).mean():3.0f} % | {100 * (V[m] >= 5).mean():3.0f} % | v2 {E['v2'][0][m].sum():.2f}, v3 {E['v3'][0][m].sum():.2f}")
def dust1(r):
    X = []
    for f in sorted(glob.glob(str(B / r / "wrf/wrfout_d02_*"))):
        with netCDF4.Dataset(f) as d:
            la, lo = d["XLAT"][0], d["XLONG"][0]; j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape); s = (slice(None), 0, j, i)
            p = d["P"][s] + d["PB"][s]; T = (d["T"][s] + 300) * (p / 1e5) ** 0.2857; c = d["DUST_1"][s] * p / (287.0 * T * (1 + 0.61 * d["QVAPOR"][s])); X += [(pd.Timestamp("".join(t.astype(str)).replace("_", " ")), float(y)) for t, y in zip(d["Times"][:], c)]
    return pd.DataFrame(X, columns=["t", "w"]).drop_duplicates("t").set_index("t").w
o = obs(); L.append("3) Dust from the CAMS boundaries alone, % of measured PM2.5, same hours (f = 0.57 / 0.72 / 0.86)")
for n, r, a, b in (("F1", "runs_bords/2020-21_propre", "2021-01-06", "2021-01-19"), ("F2", "runs_bords/2020-21_poussiere", "2021-03-18", "2021-03-31"), ("F3", "runs_bords/2021-22_propre", "2021-12-19", "2022-01-01")):
    s = pd.concat([dust1(r), o], axis=1, keys=["w", "o"])[a:b].dropna(); L.append(f"   {n} : " + " / ".join(f"{100 * f * s.w.sum() / s.o.sum():.1f}" for f in (0.57, 0.72, 0.86)) + f" % ({len(s)} h)")
L.append("4) MODIS AOD over N'Djamena at the passes : mean | correlation with the hour of PM2.5 that contains the pass")
for (n, r), (a, b) in zip(RUN[:4], (("2021-01-06", "2021-01-19"), ("2021-03-18", "2021-03-31"), ("2021-12-19", "2022-01-01"), ("2022-12-09", "2022-12-22"))):
    m = af.modis(B / r / "wrf", pd.date_range(a, b)); m = m[m.zone == "ndjamena"]; x = o.reindex(m.t.dt.tz_convert(None) + H).values; k = ~np.isnan(x); L.append(f"   {n[:2]} : {m.modis.mean():.2f} | r = {np.corrcoef(m.modis.values[k], x[k])[0, 1]:+.2f} ({k.sum()} passes)")
txt = "\n".join(L); print(txt); (B / "synthese/controles_entrees_modele.txt").write_text(txt + "\n")
