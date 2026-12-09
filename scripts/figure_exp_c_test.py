"""Test de l'expérience C (poussière AFWA + combustion DACCIWA2 2018), 6–8 janvier 2021, ambassade : composition et face à la mesure."""
import os
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = os.path.expanduser("~/WRF_RUNS/ndjamena_chem_test/")
c = pd.read_csv(R + "wrf_exp_c_test/serie_exp_c_d02.csv", index_col=0, parse_dates=True)
a = pd.read_csv(R + "wrf_era5_mynn9_afwa/serie_ndjamena_test_d02.csv", index_col=0, parse_dates=True)
P = slice("2021-01-06", "2021-01-08 23:00"); c, a = c.loc[P], a.loc[P]
obs = a.obs; comb = c.bc + c.mo + c.sulfate + c.p25
d = pd.DataFrame({"obs": obs, "pous": c.poussiere, "comb": comb, "tot": c.pm25_wrf, "pous_A": a.pm25_poussiere})
m = d.dropna(subset=["obs"]); hl = m.index.tz_convert("Africa/Ndjamena").hour
OR, VI, K, GR = "#c0622b", "#5e3c99", "#222222", "#9a9a9a"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 3, figsize=(17, 4.9), gridspec_kw={"width_ratios": [2.2, 1.2, 1]})
x = ax[0]
x.stackplot(d.index, d.pous, comb, colors=[OR, VI], alpha=0.75, labels=["poussière désertique (WRF)", "combustion (WRF : BC + matière organique)"])
x.plot(d.index, d.obs, color=K, lw=1.6, label="mesuré, ambassade")
x.set(ylabel="PM2.5 (µg/m³)", title=f"a) Heure par heure — r mesure/WRF : poussière seule {m.obs.corr(m.pous):.2f}, poussière + combustion {m.obs.corr(m.tot):.2f}")
x.legend(frameon=False, fontsize=8.5, loc="upper left")
x = ax[1]
for col, coul, lab in [("obs", K, "mesuré"), ("tot", "#333399", "WRF poussière + combustion"), ("pous", OR, "WRF poussière seule"), ("comb", VI, "WRF combustion seule")]:
    g = m.groupby(hl)[col].median(); x.plot(g.index, g, "o-" if col == "obs" else "-", color=coul, lw=2 if col in ("obs", "tot") else 1.3, ms=3.5, label=lab)
x.set(xticks=range(0, 24, 3), xlabel="heure locale", ylabel="PM2.5 médian (µg/m³)", title="b) Cycle diurne (médianes)"); x.legend(frameon=False, fontsize=8)
x = ax[2]
moy = [m.obs.mean(), m.pous.mean(), m.comb.mean()]
x.bar([0], [moy[1]], 0.55, color=OR, label=f"poussière désertique {moy[1]:.0f} ({100 * moy[1] / moy[0]:.0f} %)")
x.bar([0], [moy[2]], 0.55, bottom=[moy[1]], color=VI, label=f"combustion {moy[2]:.0f} ({100 * moy[2] / moy[0]:.0f} %)")
x.bar([0], [max(moy[0] - moy[1] - moy[2], 0)], 0.55, bottom=[moy[1] + moy[2]], color=GR, label=f"reste {moy[0] - moy[1] - moy[2]:.0f} ({100 * (moy[0] - moy[1] - moy[2]) / moy[0]:.0f} %)")
x.plot([0], [moy[0]], "_", color=K, ms=40, mew=2.5, label=f"mesuré {moy[0]:.0f}")
x.set(xlim=[-0.8, 0.8], xticks=[], ylabel="PM2.5 moyen (µg/m³)", title="c) Partage moyen, heures mesurées"); x.legend(frameon=False, fontsize=8.5, loc="lower left", bbox_to_anchor=(0, -0.42))
fig.suptitle("Test de l'expérience C — WRF-Chem GOCART : poussière AFWA + combustion DACCIWA2 (2018), 9 km, ERA5, MYNN — N'Djamena, 6–8 janvier 2021", fontsize=11.5)
fig.tight_layout(rect=[0, 0, 1, 0.94]); fig.savefig(R + "fig_exp_c_test.png", dpi=125, bbox_inches="tight")
print("poussière C − A : écart max", float((d.pous - d.pous_A).abs().max()))
print("moyennes (heures mesurées)", {k: round(float(v), 1) for k, v in m.mean().items()})
for n, q in [("nuit 0–7 h", (hl < 7)), ("matin 7–12", (hl >= 7) & (hl < 12)), ("après-midi 12–18", (hl >= 12) & (hl < 18)), ("soir 18–24", hl >= 18)]:
    print(n, {k: round(float(v), 0) for k, v in m[q][["obs", "pous", "comb", "tot"]].mean().items()})
