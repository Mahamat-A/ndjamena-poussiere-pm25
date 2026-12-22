"""Is local pollution the same on dust days and on the other days? And why were morning and evening reports removed from the definition of a dust day?
(22/12/2026, after the audit.) No model. Uses fourchette_observee_v3.py (same day classes), the Embassy series, NOAA ISD reports and CAMS (dust AOD at the nearest point).
  1) share of METAR with dust (code, or visibility <= 5 km) by hour, and median wind of these reports ;
  2) four classes of days compared: afternoon PM2.5 (14-16 UTC), following night (02-05 UTC), CAMS dust AOD, evening increase ;
  3) evening increase (19-21 h minus 14-16 h local time, good hours only) on dust days and on the other days: all, by month, by evening wind ;
  4) placebo: other days treated as dust days ;
  5) dust days that only the SYNOP reports show.   Output: synthese/test_niveau_local.txt"""
import importlib.util, glob
from pathlib import Path
import numpy as np, pandas as pd
B = Path(__file__).resolve().parents[1]; sp = importlib.util.spec_from_file_location("f3", B / "scripts/fourchette_observee_v3.py"); F = importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
H = pd.Timedelta(hours=1); rng = np.random.default_rng(0); L = []; S = [11, 12, 1, 2, 3]
g = pd.read_csv(B / "synthese/fourchette_v3_jours.csv", index_col=0, parse_dates=True); autres = ~g.poussiere
ind = (F.w1.isin(F.POUS) | F.w2.isin(F.POUS) | ((F.vm <= 5) & ~F.pluie)); k = F.m.index.month.isin(S) & F.met & (F.m.index >= "2020-11-01") & (F.m.index < "2025-04-01")   # period of the study only
w = pd.concat([pd.read_csv(f, low_memory=False, usecols=["DATE", "WND", "REPORT_TYPE"]) for f in sorted((B / "donnees/isd/ndjamena_complet").glob("20*.csv"))]); W = w.WND.astype(str).str.split(",", expand=True)
v = pd.Series(np.where(W[4].isin(list("0145 9")), pd.to_numeric(W[3], errors="coerce") / 10, np.nan), index=pd.to_datetime(w.DATE)).sort_index(); v = v[v < 90]
z_ = (w.REPORT_TYPE == "FM-15").values; vq = pd.Series(np.where(W[4].isin(list("0145 9")), pd.to_numeric(W[3], errors="coerce") / 10, np.nan)[z_], index=pd.to_datetime(w.DATE[z_])).sort_index(); vq = vq[vq < 90]   # wind of the METAR themselves
L.append("1) METAR with dust, November to March, winters 2020-21 to 2024-25, % by hour (UTC) : " + ", ".join(f"{h}h {100 * x:.0f}" for h, x in ind[k].groupby(F.h[k]).mean().items() if 5 <= h <= 19))
vh = vq[~vq.index.duplicated()].reindex(F.m.index); L.append("   median wind of these reports (m/s) : " + ", ".join(f"{h}h {x:.1f}" for h, x in vh[k & ind.values].groupby(F.h[k & ind.values]).median().items() if 5 <= h <= 19))
q = F.a0[F.a0.qc == 0].pm25; jour = lambda s, a, b, dec=0: s[(s.index.hour >= a) & (s.index.hour <= b)].groupby(lambda t: t.normalize() - pd.Timedelta(days=dec)).mean().reindex(g.index)
g["apm"], g["nuit"], g["pic"], g["vs"] = jour(q, 14, 16), jour(q, 2, 5, 1), jour(q, 18, 20) - jour(q, 13, 15), jour(v, 17, 20)
fc = sorted(glob.glob(str(B / "donnees/cams_point/cams_eac4_ndjamena_20??.nc"))) or sorted(glob.glob(str(B / "donnees/cams_point/cams_eac4_ndjamena_20??.nc")))
import xarray as xr
c = pd.concat(xr.open_dataset(x).sel(latitude=12.1, longitude=15.0, method="nearest").to_dataframe() for x in fc); c.index = pd.DatetimeIndex(c.index); c = c[~c.index.duplicated()]; g["aod"] = c.duaod550.resample("D").mean().reindex(g.index)
mat, soir = F.indice(6, 8).reindex(g.index, fill_value=False), F.indice(17, 18).reindex(g.index, fill_value=False)
C = [("clear all day", g.clair), ("dust only at 17-18 UTC", autres & soir & ~mat & ~g.clair), ("dust only at 06-08 UTC", autres & mat & ~soir & ~g.clair), ("dust at both, not at midday", autres & mat & soir & ~g.clair), ("dust at midday (09-16 UTC)", g.poussiere)]
L.append("2) medians by class : days | PM2.5 14-16 UTC | next night | CAMS dust AOD | evening increase")
for n, z in C: x = g[z]; L.append(f"   {n:<30s} {len(x):4d} | {x.apm.median():4.0f} | {x.nuit.median():4.0f} | {x.aod.median():.2f} | {x.pic.median():4.0f}")
def ecart(x, y, n=4000):
    x, y = x.dropna().values, y.dropna().values; e = [np.median(rng.choice(y, len(y))) - np.median(rng.choice(x, len(x))) for _ in range(n)]; return np.median(y) - np.median(x), *np.percentile(e, [2.5, 97.5])
P, A = g[g.poussiere], g[autres]; f3 = lambda x, y: "%+.0f [%+.0f ; %+.0f]" % ecart(x, y)
L.append(f"3) evening increase : other days {A.pic.median():.0f}, dust days {P.pic.median():.0f} µg/m3 ; difference {f3(A.pic, P.pic)} ; ratio {P.pic.median() / A.pic.median():.2f}")
L.append("   by month (other / dust) : " + " ; ".join(f"{n} {A.pic[A.index.month == m].median():.0f}/{P.pic[P.index.month == m].median():.0f}" for m, n in zip(S, ("Nov", "Dec", "Jan", "Feb", "Mar"))))
b = g.vs.quantile([0, 1 / 3, 2 / 3, 1]).values; g["cv"] = pd.cut(g.vs, b, labels=[1, 2, 3], include_lowest=True).astype(float)   # thirds of the evening wind, upper limit included: each day in one class only
L.append(f"   evening wind (17-20 UTC), median : other days {A.vs.median():.1f}, dust days {P.vs.median():.1f} m/s")
for i in range(3): z = g.cv == i + 1; x, y = g[z & autres], g[z & g.poussiere]; L.append(f"   evening wind {b[i]:.1f}-{b[i + 1]:.1f} m/s : other {x.pic.median():.0f} ({x.pic.notna().sum()} d), dust {y.pic.median():.0f} ({y.pic.notna().sum()} d), difference {f3(x.pic, y.pic)}")
o = []; o2 = []
for t in A.index: z = A.pm[(abs((A.index - t).days) <= 15) & (A.index != t)]; o.append(z.median()); o2.append(z.mean())
L.append(f"4) placebo, other days treated as dust days : {100 * (A.pm - o).clip(lower=0).sum() / A.pm.sum():.0f} % (median, as in the method), {100 * (A.pm - o2).sum() / A.pm.sum():.0f} % (mean, negative values kept)")
mt = F.par_jour(ind & F.met, 9, 16).any().reindex(g.index, fill_value=False).astype(bool); sy = g.poussiere & ~mt
L.append(f"5) dust days seen only in SYNOP reports (no METAR with dust or <= 5 km between 09 and 16 UTC) : {int(sy.sum())} of {int(g.poussiere.sum())} ; they bring {100 * g.desert_bas[sy].sum() / g.pm.sum():.1f} of the {100 * g.desert_bas.sum() / g.pm.sum():.1f} points of the lower limit")
for n, z in (("clear all day", g.clair), ("dust in SYNOP only", sy), ("dust in METAR", g.poussiere & mt)): L.append(f"   {n:<20s} {int(z.sum()):4d} d | median daily PM2.5 {g.pm[z].median():.0f} | 14-16 UTC {g.apm[z].median():.0f} | CAMS dust AOD {g.aod[z].median():.2f}")
g[["pic", "vs", "cv", "apm", "nuit", "aod"]].round(3).to_csv(B / "synthese/test_niveau_local_jours.csv", index_label="jour")
txt = "\n".join(L); print(txt); (B / "synthese/test_niveau_local.txt").write_text(txt + "\n")
