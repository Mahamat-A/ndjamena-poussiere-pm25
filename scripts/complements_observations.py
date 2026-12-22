"""Rapport v2.0 : compléments d'observation (22/12/2026). a) CAMS EAC4 contre la mesure, selon la part de poussière dans l'AOD de CAMS ;
b) visibilité <= 5 km par fenêtre (METAR seuls, FM-15) ; c) cycle journalier. Sortie : synthese/complements_observations.txt.
Not in the repository: CAMS point files (Copernicus); without them part a is skipped."""
import glob, re
from pathlib import Path
import numpy as np, pandas as pd
B = Path(__file__).resolve().parents[1]; H = pd.Timedelta(hours=1); L = []
m = pd.concat([pd.read_csv(f, low_memory=False, usecols=["DATE", "VIS", "REPORT_TYPE"]) for f in sorted((B / "donnees/isd/ndjamena_complet").glob("20*.csv"))]); m["t"] = pd.to_datetime(m.DATE)
v = pd.to_numeric(m.VIS.astype(str).str.split(",").str[0], errors="coerce") / 1000; vis = pd.Series(v.values, index=m.t).sort_index(); vis = vis[vis < 999]
met = pd.Series(v[m.REPORT_TYPE == "FM-15"].values, index=m.t[m.REPORT_TYPE == "FM-15"]).sort_index(); met = met[met < 999]
fc = sorted(glob.glob(str(B / "donnees/cams_point/cams_eac4_ndjamena_20??.nc")))
if fc:
    import xarray as xr
    a = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True); a = a[~a.index.duplicated()]; a.index = a.index.tz_convert(None)
    k = np.array([(q == 0) or bool((q & 13) > 0 and (vis[t - H:t + H] <= 5).any()) for t, q in zip(a.index, a.qc)]); o = a[k].pm25
    c = pd.concat(xr.open_dataset(x).sel(latitude=12.1, longitude=15.0, method="nearest").to_dataframe() for x in fc); c.index = pd.DatetimeIndex(c.index); c = c[~c.index.duplicated()]
    j = pd.DataFrame({"o": o, "c": c.pm2p5 * 1e9, "d": c.duaod550, "t": c.aod550}).dropna(); d = j.resample("D").mean().dropna(); d["part"] = d.d / d.t
    for n, x in (("tous les jours", d), ("poussière < 50 % de l'AOD CAMS", d[d.part < 0.5]), ("poussière >= 50 %", d[d.part >= 0.5]), ("nov.-mars, poussière < 50 %", d[(d.part < 0.5) & d.index.month.isin([11, 12, 1, 2, 3])]), ("nov.-mars, poussière >= 50 %", d[(d.part >= 0.5) & d.index.month.isin([11, 12, 1, 2, 3])])):
        L.append(f"a) CAMS, {n} : {len(x)} jours ; mesure {x.o.mean():.0f}, CAMS {x.c.mean():.0f} µg/m³ ({100 * (x.c.mean() / x.o.mean() - 1):+.0f} %) ; r journalier {x.o.corr(x.c):.2f}")
F = pd.read_csv(B / "donnees/fenetres.csv")
for _, f in F.iterrows():
    x = met[f.debut:f.fin]; L.append(f"b) {f.saison} {f.type:10s} {f.debut} -> {f.fin} : visibilité <= 5 km {100 * (x <= 5).mean():.0f} % de {len(x)} METAR")
# c) daily cycle (medians, local time)
q = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True); q = q[~q.index.duplicated()]; q.index = q.index.tz_convert(None)
q = q[[(z == 0) or bool((z & 13) > 0 and (vis[t - H:t + H] <= 5).any()) for t, z in zip(q.index, q.qc)]].pm25; hl = q.groupby((q.index.hour + 1) % 24).median()
L.append("c) cycle journalier, médianes en heure locale : " + ", ".join(f"{h:02d}h {x:.0f}" for h, x in hl.items()))
txt = "\n".join(L); print(txt); (B / "synthese/complements_observations.txt").write_text(txt + "\n")
