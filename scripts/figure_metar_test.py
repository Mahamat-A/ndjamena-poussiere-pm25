"""WRF-Chem (ERA5, 9 km) face aux METAR de l'aéroport FTTJ, 6–8 janvier 2021. Bandes beiges : « DU » (poussière) au METAR."""
import os
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import metar_wrf as m
R = os.path.expanduser("~/WRF_RUNS/ndjamena_chem_test/")
o = m.metar().loc["2021-01-06":"2021-01-08 23:00"]
lire = lambda r: pd.read_csv(R + r + "/metar_wrf_d02.csv", index_col=0, parse_dates=True).loc["2021-01-06":"2021-01-08 23:00"]
my, ys, go = lire("wrf_era5_mynn9_afwa"), lire("wrf_era5"), lire("wrf_era5_mynn9")
K, OR, BL, GR = "#222222", "#c0622b", "#1f5fa8", "#9a9a9a"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 2, figsize=(15, 8.5), sharex=True)
du = o.index[o.temps_present.fillna("").str.contains("DU")]
for a in ax.flat:
    for t in du: a.axvspan(t - pd.Timedelta(minutes=30), t + pd.Timedelta(minutes=30), color="#e8c89a", alpha=0.6, lw=0)
    for j in pd.date_range("2021-01-06 18:00", "2021-01-08 18:00", freq="D"): a.axvspan(j, j + pd.Timedelta(hours=12), color="k", alpha=0.04, lw=0)
a = ax[0, 0]
a.plot(o.index, o.vent10, "o", color=K, ms=3.5, label="METAR")
a.plot(my.index, my.vent10, color=OR, lw=2, label=f"WRF MYNN (biais {m.scores(my.vent10, o.vent10)['biais']:+.1f} m/s)")
a.plot(ys.index, ys.vent10, color=BL, lw=1.4, label=f"WRF YSU (biais {m.scores(ys.vent10, o.vent10)['biais']:+.1f} m/s)")
a.set(ylabel="vent à 10 m (m/s)", title="a) Force du vent"); a.legend(frameon=False, fontsize=8.5)
a = ax[0, 1]
a.plot(o.index, o.dir10, "o", color=K, ms=3.5, label="METAR")
a.plot(my.index, my.dir10, ".", color=OR, ms=6, label=f"WRF MYNN (écart moyen {m.ecart_dir(my.dir10, o.dir10.reindex(my.index)).mean():+.0f}°)")
a.plot(ys.index, ys.dir10, ".", color=BL, ms=4, label=f"WRF YSU (écart moyen {m.ecart_dir(ys.dir10, o.dir10.reindex(ys.index)).mean():+.0f}°)")
a.set(ylim=[-5, 120], yticks=[0, 30, 60, 90, 120], ylabel="direction d'où vient le vent (°)", title="b) Direction (0 = nord, 90 = est)")
a.legend(frameon=False, fontsize=8.5)
a = ax[1, 0]
a.plot(o.index, o.t2, "o", color=K, ms=3.5, label="METAR température")
a.plot(my.index, my.t2, color=OR, lw=2, label=f"WRF MYNN température (biais {m.scores(my.t2, o.t2)['biais']:+.1f} °C)")
a.plot(o.index, o.td2, "s", color=K, ms=3, mfc="none", label="METAR point de rosée")
a.plot(my.index, my.td2, color=OR, lw=1.2, ls="--", label=f"WRF MYNN point de rosée (biais {m.scores(my.td2, o.td2)['biais']:+.1f} °C)")
a.set(ylabel="°C", ylim=[-8, 56], title="c) Température et point de rosée à 2 m"); a.legend(frameon=False, fontsize=8.5, ncol=2, loc="upper left")
a = ax[1, 1]
a.plot(o.index, o.vis / 1000, "o-", color=K, ms=3.5, lw=0.8, label="METAR (toutes particules)")
a.plot(my.index, my.vis / 1000, color=OR, lw=2, label="WRF AFWA (poussière désertique seule)")
a.plot(go.index, go.vis / 1000, color=GR, lw=1.4, label="WRF GOCART (poussière désertique seule)")
a.set(ylim=[0, 10.5], ylabel="visibilité (km), plafond 10 km", title="d) Visibilité"); a.legend(frameon=False, fontsize=8.5, loc="lower left")
for a in ax[1]: a.set_xlabel("UTC (bandes grises : nuit 18–06 h ; beige : DU au METAR)")
fig.suptitle("WRF-Chem (ERA5, 9 km) face aux METAR de l'aéroport de N'Djamena (FTTJ), 6–8 janvier 2021", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.96]); fig.savefig(R + "fig_metar_test.png", dpi=125); print("ok")
