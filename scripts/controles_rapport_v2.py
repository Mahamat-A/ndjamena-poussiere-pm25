"""Rapport v2.0 : contrôle des chiffres secondaires (22/12/2026) : climat de N'Djamena (ISD), colonne de poussière au-dessus de N'Djamena (WRF, optique de Kok, contre CAMS),
critères 5, 6 et 8 de la fenêtre F2 (v3) avec la coupure aérodynamique. Sortie : synthese/controles_rapport_v2.txt."""
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
B = Path(__file__).resolve().parents[1]; L = []
i = pd.concat([pd.read_csv(f, low_memory=False, usecols=["DATE", "WND", "TMP", "REPORT_TYPE"]) for f in sorted((B / "donnees/isd/ndjamena_complet").glob("20*.csv"))]); t = pd.to_datetime(i.DATE)
T = i.TMP.astype(str).str.split(",", expand=True); T = pd.Series(np.where(T[1].isin(list("0145 9")), pd.to_numeric(T[0], errors="coerce") / 10, np.nan), index=t).sort_index(); T = T[T.abs() < 60]
x = T.resample("D").agg(["max", "count"]); x = x[x["count"] >= 8]["max"]; L.append("température maximale journalière moyenne par mois : " + ", ".join(f"{m}:{v:.1f}" for m, v in x.groupby(x.index.month).mean().items()))
W = i.WND.astype(str).str.split(",", expand=True); d = pd.Series(pd.to_numeric(W[0], errors="coerce").values, index=t); s = pd.Series(pd.to_numeric(W[3], errors="coerce").values / 10, index=t); k = (d <= 360) & (s < 90) & (s > 0)
n = ((d > 337.5) | (d <= 22.5)); no = (d > 315) | (d <= 45); m_ = (s < 90) & ((d <= 360) | (s == 0) | (d == 999))
L.append("vent du nord (secteur 337,5-22,5), % des vents avec direction : " + ", ".join(f"{m}:{100 * n[k & (d.index.month == m)].mean():.0f}" for m in (11, 12, 1, 2, 3)) + " ; secteur 315-45 : " + ", ".join(f"{m}:{100 * no[k & (d.index.month == m)].mean():.0f}" for m in (11, 12, 1, 2, 3)) + " ; secteur 337,5-22,5 en % de toutes les observations : " + ", ".join(f"{m}:{100 * (n & k)[m_ & (d.index.month == m)].mean():.0f}" for m in (11, 12, 1, 2, 3)))
for nom, r, a, b, an in (("F1", "runs_v2/2020-21_propre/wrf", "2021-01-06", "2021-01-19", ("2021",)), ("F2", "runs_v2/2020-21_poussiere/wrf", "2021-03-18", "2021-03-31", ("2021",)), ("F3", "runs_v2/2021-22_propre/wrf", "2021-12-19", "2022-01-01", ("2021", "2022")), ("F5", "tests/2022-23_propre_A300_veg/wrf", "2022-12-09", "2022-12-22", ("2022",))):
    with netCDF4.Dataset(B / r / "aod_poussiere_d01.nc") as f:
        la, lo = f["lat"][:, 0], f["lon"][0]; w = pd.Series(np.asarray(f["aod_poussiere_550"][:, np.abs(la - 12.1348).argmin(), np.abs(lo - 15.0557).argmin()]), index=pd.to_datetime(f["temps"][:], unit="h", origin="2000-01-01"))
    C = []
    for y in an:
        with netCDF4.Dataset(B / f"donnees/cams_point/cams_eac4_ndjamena_{y}.nc") as f: C.append(pd.Series(np.asarray(f["duaod550"][:]).reshape(len(f["valid_time"]), -1)[:, 0], index=pd.DatetimeIndex(pd.to_datetime(netCDF4.num2date(f["valid_time"][:], f["valid_time"].units).astype(str)))))
    c = pd.concat(C); j = pd.concat([w, c], axis=1, keys=["w", "c"], sort=True)[a:b].dropna(); L.append(f"colonne à N'Djamena, {nom} (configuration v2) : AOD poussière WRF {j.w.mean():.3f}, CAMS {j.c.mean():.3f}, rapport {j.w.mean() / j.c.mean():.2f} ({len(j)} échéances)")
s = pd.read_csv(B / "synthese/serie_f2_v3.csv", index_col=0, parse_dates=True).dropna(); j = s.resample("D").mean(); med = j.pm25_mesure.median(); ap = s[(s.index.hour >= 12) & (s.index.hour <= 15)]
for n_, z in (("fond (jours <= médiane)", j[j.pm25_mesure <= med]), ("épisodes (jours > médiane)", j[j.pm25_mesure > med])): L.append(f"critère 8a, v3, {n_} : {len(z)} jours ; mesure {z.pm25_mesure.mean():.0f}, WRF {z.poussiere_v3.mean():.0f}, rapport {z.poussiere_v3.mean() / z.pm25_mesure.mean():.2f} (bas-haut {z.poussiere_v3.mean() / z.pm25_mesure.mean() * .57 / .72:.2f}-{z.poussiere_v3.mean() / z.pm25_mesure.mean() * .86 / .72:.2f})")
L.append(f"critère 6, v3 : r journalier {j.pm25_mesure.corr(j.poussiere_v3):.2f} ; rapport de l'après-midi (12-15 UTC) / rapport moyen {(ap.poussiere_v3.mean() / ap.pm25_mesure.mean()) / (s.poussiere_v3.mean() / s.pm25_mesure.mean()):.2f}")
sans = s[s.index.normalize() != pd.Timestamp("2021-03-28")]; L.append(f"horaire : r {s.pm25_mesure.corr(s.poussiere_v3):.2f}")
txt = "\n".join(L); print(txt); (B / "synthese/controles_rapport_v2.txt").write_text(txt + "\n")
