"""Effet du rappel vers ERA5 (grid nudging d01, vent et température au-dessus de la couche limite) sur le test AFWA,
6–8 janvier 2021 : vent et direction face aux METAR, PM2.5 de poussière face à l'ambassade, AOD face à MODIS."""
import os
import numpy as np, pandas as pd, netCDF4, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.interpolate import RegularGridInterpolator
import metar_wrf as m, modis_gibs as mg
R = os.path.expanduser("~/WRF_RUNS/ndjamena_chem_test/")
RUNS = {"sans rappel": ("wrf_era5_mynn9_afwa", "#c0622b"), "avec rappel vers ERA5": ("wrf_era5_mynn9_afwa_rappel", "#6a3d9a")}
P = slice("2021-01-06", "2021-01-08 23:00")
o = m.metar().loc[P]
met = {k: pd.read_csv(R + r + "/metar_wrf_d02.csv", index_col=0, parse_dates=True).loc[P] for k, (r, _) in RUNS.items()}
ser = {k: pd.read_csv(R + r + "/serie_ndjamena_test_d02.csv", index_col=0, parse_dates=True).loc[P] for k, (r, _) in RUNS.items()}
obs = ser["sans rappel"].obs

# AOD face à MODIS (Terra 09 UTC, Aqua 12 UTC), trois zones
BOITES = {"N'Djamena ±0,5°": (11.6, 12.6, 14.5, 15.5), "Bodélé–Kanem": (15, 18, 13, 19), "sud-ouest 9–12° N": (9, 12, 9, 14)}
lignes = []
for k, (r, _) in RUNS.items():
    with netCDF4.Dataset(R + r + "/aod_poussiere_d01.nc") as d:
        T = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = d["aod_poussiere_550"][:]; la, lo = d["lat"][:], d["lon"][:]
    for jour in ["2021-01-06", "2021-01-07", "2021-01-08"]:
        for sat, h in [("Terra", 9), ("Aqua", 12)]:
            mo, mla, mlo, *_ = mg.lire(mg.DOS / f"{sat}_DB_{jour}.png")
            f = RegularGridInterpolator((la[:, 0], lo[0, :]), A[T.get_loc(pd.Timestamp(f"{jour} {h:02d}:00"))], bounds_error=False)
            LA, LO = np.meshgrid(mla, mlo, indexing="ij"); w = f((LA, LO))
            for nb, (a, b, c, e) in BOITES.items():
                q = (LA >= a) & (LA <= b) & (LO >= c) & (LO <= e) & np.isfinite(mo) & np.isfinite(w)
                if q.sum() > 30:
                    lignes.append({"run": k, "zone": nb, "MODIS": mo[q].mean(), "WRF": w[q].mean()})
aod = pd.DataFrame(lignes).groupby(["zone", "run"])[["MODIS", "WRF"]].mean().round(2)

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 2, figsize=(15, 8.5))
a = ax[0, 0]; a.plot(o.index, o.vent10, "o", color="#222", ms=3.5, label="METAR")
for k, (r, c) in RUNS.items():
    a.plot(met[k].index, met[k].vent10, color=c, lw=2, label=f"{k} (biais {m.scores(met[k].vent10, o.vent10)['biais']:+.1f} m/s, r {m.scores(met[k].vent10, o.vent10)['r']:.2f})")
a.set(ylabel="vent à 10 m (m/s)", title="a) Force du vent, aéroport"); a.legend(frameon=False, fontsize=8.5)
a = ax[0, 1]; a.plot(o.index, o.dir10, "o", color="#222", ms=3.5, label="METAR")
for k, (r, c) in RUNS.items():
    e = m.ecart_dir(met[k].dir10, o.dir10.reindex(met[k].index)).dropna()
    a.plot(met[k].index, met[k].dir10, ".", color=c, ms=6, label=f"{k} (écart {e.mean():+.0f}°, absolu {e.abs().mean():.0f}°)")
a.set(ylim=[-5, 120], yticks=[0, 30, 60, 90, 120], ylabel="direction (°)", title="b) Direction du vent, aéroport (0 = nord, 90 = est)")
a.legend(frameon=False, fontsize=8.5)
a = ax[1, 0]; a.plot(obs.index, obs, color="#222", lw=2, label="mesuré (PM2.5 total, ambassade)")
for k, (r, c) in RUNS.items():
    s = ser[k].pm25_poussiere; dd = pd.concat([s, obs], axis=1).dropna()
    a.plot(s.index, s, color=c, lw=1.8, label=f"{k} (r = {dd.iloc[:, 0].corr(dd.iloc[:, 1]):.2f}, moy. {s.mean():.0f})")
a.set(ylabel="PM2.5 (µg/m³)", title=f"c) PM2.5 de poussière à l'ambassade (mesure moy. {obs.mean():.0f})"); a.legend(frameon=False, fontsize=8.5, loc="upper left")
a = ax[1, 1]
zones = list(BOITES); x = np.arange(len(zones))
a.bar(x - 0.27, [aod.loc[(z, "sans rappel"), "MODIS"] for z in zones], 0.25, color="#222", label="MODIS Deep Blue")
for n, (k, (r, c)) in enumerate(RUNS.items()):
    a.bar(x + n * 0.27, [aod.loc[(z, k), "WRF"] for z in zones], 0.25, color=c, label=f"WRF {k}")
a.set(xticks=x, xticklabels=zones, ylabel="AOD 550 nm, moyenne des 6 passages", title="d) Épaisseur optique face à MODIS (pixels communs)")
a.legend(frameon=False, fontsize=8.5)
fig.suptitle("Test du rappel vers ERA5 (d01, vent et température au-dessus de la couche limite) — WRF-Chem AFWA, 27/9 km, MYNN, 6–8 janvier 2021", fontsize=11.5)
fig.tight_layout(rect=[0, 0, 1, 0.95]); fig.savefig(R + "fig_rappel.png", dpi=125)
print(aod)
for k in RUNS:
    h = ser[k].index.hour; s = ser[k].pm25_poussiere
    print(k, {n: round(float(s[msk].mean()), 0) for n, msk in [("nuit", h < 8), ("matin", (h >= 8) & (h < 12)), ("après-midi", (h >= 12) & (h < 17)), ("soir", h >= 17)]})
