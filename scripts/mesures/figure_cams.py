"""Figure : CAMS EAC4 contre mesures de l'ambassade (série, nuage saison sèche, cycle diurne)."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from comparer_cams import J, c, o3
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
BLEU, ORANGE, GRIS = "#1f5fa8", "#c0622b", "#9a9a9a"
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
a = ax[0]
d = J[["obs", "cams"]].asfreq("D")
a.plot(d.index, d.obs.rolling(15, min_periods=8, center=True).mean(), color="k", lw=1.5, label="mesuré (ambassade)")
a.plot(d.index, d.cams.rolling(15, min_periods=8, center=True).mean(), color=ORANGE, lw=1.5, label="CAMS EAC4 (mêmes jours)")
a.set(ylabel="PM2.5 (µg/m³), moyenne glissante 15 jours", title="a) Mesure et CAMS (trous laissés vides)")
a.legend(frameon=False)
a = ax[1]
s = J[J.saison == "sèche"]
for typ, col, lab in [("sans poussière", BLEU, "sans poussière à l'aéroport"), ("intermédiaire", GRIS, "intermédiaire"),
                      ("poussière", ORANGE, "poussière ≥ 6 h (DU/HZ)")]:
    g = s[s.type == typ]
    a.scatter(g.cams, g.obs, s=10, color=col, alpha=0.6, label=f"{lab} (n={len(g)}, r={g[['obs','cams']].corr().iloc[0,1]:.2f})")
lim = [5, 1000]
a.plot(lim, lim, "k--", lw=0.8)
a.set(xscale="log", yscale="log", xlim=lim, ylim=lim, xlabel="CAMS PM2.5 journalier (µg/m³)",
      ylabel="PM2.5 mesuré journalier (µg/m³)", title="b) Saison sèche (nov–avr), jour par jour")
a.legend(frameon=False, fontsize=8, loc="upper left")
a = ax[2]
seche = c.index.month.isin([11, 12, 1, 2, 3, 4]) & o3.notna().values
h = (c[seche].index.hour + 1) % 24
ob = o3[seche].groupby(h).median().sort_index(); cm = c["pm2p5"][seche].groupby(h).median().sort_index()
a.plot(ob.index, ob, "o-", color="k", label="mesuré")
a.plot(cm.index, cm, "o-", color=ORANGE, label="CAMS")
a.set(xticks=range(1, 24, 3), xlabel="heure locale (pas de 3 h de CAMS)", ylabel="PM2.5 médian (µg/m³)",
      title="c) Cycle diurne, saison sèche")
a.annotate("pic du soir absent\nde CAMS", xy=(19, ob.loc[19]), xytext=(9.5, 150), arrowprops=dict(arrowstyle="->", lw=0.8), fontsize=9)
a.legend(frameon=False)
fig.suptitle("N'Djamena : CAMS EAC4 face aux mesures de l'ambassade des États-Unis (2020–2025, 997 jours mesurés)", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig("ndjamena_cams_vs_mesures.png", dpi=130)
