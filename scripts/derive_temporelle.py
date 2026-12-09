"""La météo de WRF s'éloigne-t-elle d'ERA5 au fil des jours simulés ? (hypothèse « durée de simulation trop longue »)
Pour chaque fenêtre : vent à 10 m et T2 de WRF (d01, toutes les 3 h) comparés à ERA5 interpolé sur la grille WRF,
jour par jour depuis le départ. Zones : intérieur du domaine (sur terre, à plus de 10 mailles des bords) et sources (16–20 N, 16,5–21 E).
Si l'erreur grandit avec le jour de simulation, la durée pose problème ; si elle reste plate, non.
Aucune nouvelle simulation.
"""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4, xarray as xr
from scipy.interpolate import RegularGridInterpolator
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]
RUNS = {"1 : 2020-21 propre": (B / "runs_v2/2020-21_propre/wrf", "2020-21_propre"),
        "2 : 2020-21 poussière": (B / "runs_v2/2020-21_poussiere/wrf", "2020-21_poussiere"),
        "5 : 2022-23 propre": (B / "tests/2022-23_propre_A300_veg/wrf", "2022-23_propre")}
SRC = (16, 20, 16.5, 21)
res = {}
for nom, (run, f5) in RUNS.items():
    fs = sorted(glob.glob(str(run / "wrfout_d01_*")))
    with netCDF4.Dataset(fs[0]) as d:
        la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0]); terre = np.asarray(d["LANDMASK"][0]) > 0.5
        t0 = pd.Timestamp(d.START_DATE.replace("_", " "))
    inter = np.zeros_like(terre); inter[10:-10, 10:-10] = True; inter &= terre
    src = terre & (la >= SRC[0]) & (la <= SRC[1]) & (lo >= SRC[2]) & (lo <= SRC[3])
    e5 = xr.open_dataset(B / f"era5/era5_{f5}_sfc.grib", engine="cfgrib", backend_kwargs={"indexpath": ""},
                         filter_by_keys={"typeOfLevel": "surface"})[["u10", "v10", "t2m"]]
    e5 = e5.sel(time=slice(t0, t0 + pd.Timedelta(days=18)))
    elat, elon = e5.latitude.values[::-1], e5.longitude.values
    lignes = []
    for f in fs:
        with netCDF4.Dataset(f) as d:
            tt = [pd.Timestamp("".join(x.astype(str)).replace("_", " ")) for x in d["Times"][:]]
            U, V, T = (np.asarray(d[k][:]) for k in ("U10", "V10", "T2"))
        for i, t in enumerate(tt):
            if t not in e5.time.values:
                continue
            x = e5.sel(time=t)
            g = lambda a: RegularGridInterpolator((elat, elon), a.values[::-1])((la, lo))
            eu, ev, et = g(x.u10), g(x.v10), g(x.t2m)
            for z, m in (("intérieur", inter), ("sources", src)):
                ws, es = np.hypot(U[i], V[i])[m], np.hypot(eu, ev)[m]
                lignes.append({"jour": (t - t0).total_seconds() / 86400, "zone": z,
                               "rmse_vent": float(np.sqrt(np.mean((U[i][m] - eu[m]) ** 2 + (V[i][m] - ev[m]) ** 2))),
                               "biais_vitesse": float(np.mean(ws - es)), "biais_T2": float(np.mean(T[i][m] - et[m]))})
    res[nom] = pd.DataFrame(lignes)
    print(nom, "départ", t0, len(lignes) // 2, "instants comparés")

fig, ax = plt.subplots(2, 3, figsize=(17, 8.5), sharex=True)
coul = {"1 : 2020-21 propre": "#2b6cb0", "2 : 2020-21 poussière": "#d4531a", "5 : 2022-23 propre": "#7b9e3a"}
txt = ["pente par jour de simulation (régression sur les jours 3 à 17, moyennes journalières)"]
for r, z in enumerate(("intérieur", "sources")):
    for c, (v, lab) in enumerate((("rmse_vent", "erreur quadratique du vent 10 m (m/s)"),
                                  ("biais_vitesse", "biais de vitesse 10 m (m/s)"), ("biais_T2", "biais T2 (K)"))):
        a = ax[r, c]
        for nom, df in res.items():
            s = df[df.zone == z].groupby(np.floor(df[df.zone == z].jour))[v].mean()
            a.plot(s.index + 0.5, s.values, "-o", ms=3, color=coul[nom], label=nom)
            k = s[s.index >= 3]; p = np.polyfit(k.index, k.values, 1)[0]
            txt.append(f"{z:9s} {v:13s} {nom:22s} moyenne {k.mean():6.2f}  pente {p:+.3f}/jour  (j3–5 {k.iloc[:3].mean():.2f} → derniers 3 j {k.iloc[-3:].mean():.2f})")
        a.axvspan(0, 3, color="0.9"); a.axhline(0, color="0.6", lw=0.7)
        a.set_title(f"{z} — {lab}", fontsize=10); a.spines[["top", "right"]].set_visible(False)
        if r == 1: a.set_xlabel("jour de simulation (gris : mise en route, exclue des analyses)")
ax[0, 0].legend(frameon=False, fontsize=8)
fig.suptitle("La météo de WRF dérive-t-elle d'ERA5 au fil de la simulation ? (d01, toutes les 3 h)", fontsize=11.5)
fig.tight_layout(); out = B / "synthese/fig_derive_temporelle.png"; fig.savefig(out, dpi=105, bbox_inches="tight")
print("\n".join(txt)); (B / "synthese/derive_temporelle.txt").write_text("\n".join(txt) + "\n"); print(out)
