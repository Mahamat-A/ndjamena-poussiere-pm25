"""Masse totale de poussière dans le domaine d01 au fil de la simulation, et émission cumulée : la poussière atteint-elle un équilibre ?"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = Path(__file__).resolve().parents[1]
RUNS = {"1 : 2020-21 propre": B / "runs_v2/2020-21_propre/wrf", "2 : 2020-21 poussière": B / "runs_v2/2020-21_poussiere/wrf",
        "5 : 2022-23 propre": B / "tests/2022-23_propre_A300_veg/wrf"}
res = {}
for nom, run in RUNS.items():
    L = []
    fs = sorted(glob.glob(str(run / "wrfout_d01_*")))
    with netCDF4.Dataset(fs[0]) as d:
        m = np.asarray(d["MAPFAC_M"][0]); aire = (d.DX / m) ** 2; t0 = pd.Timestamp(d.START_DATE.replace("_", " "))
        la = np.asarray(d["XLAT"][0]); lo = np.asarray(d["XLONG"][0])
    for f in fs:
        with netCDF4.Dataset(f) as d:
            for t in range(d["U"].shape[0]):
                mut = np.asarray(d["MU"][t] + d["MUB"][t])
                dp = np.abs((np.asarray(d["C1H"][t])[:, None, None] * mut + np.asarray(d["C2H"][t])[:, None, None]) * np.asarray(d["DNW"][t])[:, None, None])
                q = sum(np.asarray(d[f"DUST_{k}"][t], dtype=float) for k in range(1, 6)) * 1e-9
                col = (q * dp / 9.81).sum(0)
                tt = pd.Timestamp("".join(d["Times"][t].astype(str)).replace("_", " "))
                L.append({"jour": (tt - t0).total_seconds() / 86400, "charge_Mt": float((col * aire).sum() / 1e9),
                          "ndj": float(col[np.abs(la[:, 0] - 12.13).argmin(), np.abs(lo[0] - 15.05).argmin()] * 1e3),
                          "emis_cumul_Mt": float((np.asarray(d["TOT_EDUST"][t]) * aire).sum() / 1e9)})
    res[nom] = pd.DataFrame(L)
fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
coul = {"1 : 2020-21 propre": "#2b6cb0", "2 : 2020-21 poussière": "#d4531a", "5 : 2022-23 propre": "#7b9e3a"}
for nom, df in res.items():
    ax[0].plot(df.jour, df.charge_Mt, color=coul[nom], label=nom)
    ax[1].plot(df.jour, df.emis_cumul_Mt, color=coul[nom])
    e = df.emis_cumul_Mt.diff() / df.jour.diff()
    tau = df.charge_Mt / e.rolling(8, min_periods=4).mean()
    ax[2].plot(df.jour, tau, color=coul[nom])
    j = lambda a, b: df[(df.jour >= a) & (df.jour < b)]
    print(f"{nom} : charge moyenne j3–6 {j(3,6).charge_Mt.mean():.2f} Mt, j6–10 {j(6,10).charge_Mt.mean():.2f}, j10–14 {j(10,14).charge_Mt.mean():.2f}, j14–17 {j(14,17).charge_Mt.mean():.2f} ; "
          f"émission j3–10 {(j(3,10).emis_cumul_Mt.iloc[-1]-j(3,10).emis_cumul_Mt.iloc[0])/7:.2f} Mt/j, j10–17 {(j(10,17).emis_cumul_Mt.iloc[-1]-j(10,17).emis_cumul_Mt.iloc[0])/7:.2f} Mt/j ; "
          f"durée de séjour médiane {np.nanmedian(tau[df.jour>=3]):.1f} j")
for a, t in zip(ax, ("a) poussière présente dans le domaine (Mt)", "b) émission cumulée depuis le départ (Mt)", "c) durée de séjour = charge / émission des 24 h (jours)")):
    a.axvspan(0, 3, color="0.9"); a.set_title(t, fontsize=10); a.set_xlabel("jour de simulation"); a.spines[["top", "right"]].set_visible(False)
ax[2].set_ylim(0, 6); ax[0].legend(frameon=False, fontsize=8)
fig.suptitle("La poussière de WRF s'accumule-t-elle au fil de la simulation ? (domaine d01)", fontsize=11.5)
fig.tight_layout(); fig.savefig(B / "synthese/fig_charge_domaine.png", dpi=105, bbox_inches="tight")
