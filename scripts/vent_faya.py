"""Vent à 10 m à Faya-Largeau (17,92 N ; 19,11 E, cœur de la zone d'émission du Djourab) : ISD contre WRF d01 (F1, F3, F5) — 08/12/2026.
Pourquoi : la relecture signale que WRF y était trop fort de +1,1 m/s en F5 ; avec un flux ∝ u*³ près du seuil, 15 % de vent en trop
peut doubler l'émission. Il faut savoir si le vent, et pas seulement l'argile, fait l'excès du Djourab.
Comparaison aux heures communes (sorties d01 toutes les 3 h) ; WRF : maille d01 la plus proche ; ISD : vitesse « WND » (m/s × 10), qualité 1/5.
Estimation de l'effet sur l'émission : rapport des moyennes de max(0, u³ − u_s³) avec u_s = 6 m/s (ordre de grandeur du seuil à 10 m),
WRF contre WRF corrigé de son biais horaire moyen (matin / après-midi / nuit). Indicatif.
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]; FY = (17.917, 19.111)
RUNS = {"F1 propre 2020-21": (B / "runs_v2/2020-21_propre/wrf", "2020-21_propre"),
        "F3 propre 2021-22": (B / "runs_v2/2021-22_propre/wrf", "2021-22_propre"),
        "F5 propre 2022-23": (B / "tests/2022-23_propre_A300_veg/wrf", "2022-23_propre")}
L, data = ["Vent à 10 m à Faya : ISD contre WRF d01 (heures communes, toutes les 3 h)"], {}
for nom, (run, tag) in RUNS.items():
    o = pd.read_csv(B / f"donnees/isd/isd_faya_{tag}.csv", low_memory=False)
    o["t"] = pd.to_datetime(o.DATE); w = o.WND.astype(str).str.split(",")
    o["v"] = pd.to_numeric(w.str[3], errors="coerce") / 10; o["q"] = w.str[4]
    o = o[(o.v < 99) & o.q.isin(["1", "5"])].groupby("t").v.mean()
    rows = []
    for f in sorted(glob.glob(str(run / "wrfout_d01_*"))):
        with netCDF4.Dataset(f) as d:
            la, lo = d["XLAT"][0], d["XLONG"][0]; j, i = np.unravel_index(((la - FY[0]) ** 2 + (lo - FY[1]) ** 2).argmin(), la.shape)
            for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                rows.append({"t": pd.Timestamp(t.replace("_", " ")), "wrf": float(np.hypot(d["U10"][k, j, i], d["V10"][k, j, i]))})
    s = pd.DataFrame(rows).drop_duplicates("t").set_index("t"); s = s[s.index >= s.index[0] + pd.Timedelta(days=3)]
    s["obs"] = o.reindex(s.index); s = s.dropna(); data[nom] = s
    h = s.index.hour; per = np.where((h >= 6) & (h <= 9), "matin", np.where((h >= 12) & (h <= 15), "après-midi", "nuit/soir"))
    b = s.groupby(per).apply(lambda g: (g.wrf - g.obs).mean())
    corr = s.wrf - pd.Series(per, index=s.index).map(b).values
    us = 6.0; f = lambda u: np.clip(u ** 3 - us ** 3, 0, None).mean()
    L.append(f"\n{nom} : {len(s)} heures communes ; biais WRF {(s.wrf - s.obs).mean():+.2f} m/s ; r {s.wrf.corr(s.obs):.2f} ; "
             f"moyennes WRF {s.wrf.mean():.1f} / ISD {s.obs.mean():.1f} m/s")
    L.append("   biais par moment : " + ", ".join(f"{k} {v:+.2f}" for k, v in b.items()) +
             f" ; effet indicatif sur l'émission (u³ au-dessus de 6 m/s) : WRF / WRF corrigé ×{f(s.wrf) / max(f(corr), 1e-9):.2f} ; "
             f"WRF / ISD ×{f(s.wrf) / max(f(s.obs), 1e-9):.2f}")
txt = "\n".join(L); print(txt); (B / "synthese/vent_faya.txt").write_text(txt + "\n")
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6), sharey=True)
for a, (nom, s) in zip(ax, data.items()):
    a.plot(s.index, s.obs, "k.", ms=5, label="ISD Faya"); a.plot(s.index, s.wrf, color="#d4531a", lw=1.3, label="WRF d01")
    a.set_title(f"{nom} : biais {(s.wrf - s.obs).mean():+.1f} m/s", fontsize=10); a.tick_params(axis="x", labelsize=7, rotation=30)
    a.spines[["top", "right"]].set_visible(False)
ax[0].set_ylabel("vent à 10 m (m/s)"); ax[0].legend(frameon=False, fontsize=8)
fig.suptitle("Vent à Faya-Largeau (cœur du Djourab) : WRF contre la station", fontsize=11.5)
out = B / "synthese/fig_vent_faya.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
