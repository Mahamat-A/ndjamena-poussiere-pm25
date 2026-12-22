"""Figures refaites pour le rapport v2.0 (22/12/2026) : séries corrigées, règle « tempete », optique de Kok, alpha = 343,45.
Lit synthese/fourchette_v3_jours.csv, test_niveau_local.txt et _jours.csv, resultats_modele_v2.txt, serie_f2_v3.csv, donnees/ (aucun chiffre du modèle recopié à la main).
Sorties (synthese/) : fig_part_desertique_observee.png, fig_test_niveau_local.png, fig_fourchette_finale.png, fig_f2_v3_complet.png.
Les figures de la v1 (mêmes noms, sauf fig_test_niveau_local) sont dans l'historique du dépôt (versions 1.0.x)."""
import re
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = Path(__file__).resolve().parents[1]; S = B / "synthese"; H = pd.Timedelta(hours=1)
GR, OR, BL, NO = "#a8a8a8", "#d4531a", "#1f5fa8", "#222222"
plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "axes.titlesize": 10.5})
g = pd.read_csv(S / "fourchette_v3_jours.csv", index_col=0, parse_dates=True).join(pd.read_csv(S / "test_niveau_local_jours.csv", index_col=0, parse_dates=True)); mois = g.index.month; P = g.poussiere
def bornes(x): return 100 * x.desert_bas.sum() / x.pm.sum(), 100 * x.desert_haut.sum() / x.pm.sum()
def fin(fig, nom): fig.tight_layout(); fig.savefig(S / nom, dpi=120, bbox_inches="tight"); plt.close(fig); print(S / nom)

# --- 1) construction de la fourchette (saison 2021-22) et fourchette par mois
fig, ax = plt.subplots(1, 2, figsize=(14.5, 4.9), gridspec_kw={"width_ratios": [1.45, 1]})
x = g["2021-11-01":"2022-03-31"].asfreq("D"); a = ax[0]
a.fill_between(x.index, x.local, x.local + x.desert_bas, color=OR, alpha=0.45, lw=0, step="mid", label="counted as desert dust (lower limit)")
a.step(x.index, x.pm, color=NO, lw=1.1, where="mid", label="measured PM2.5, daily mean"); a.plot(x.index, x.local, color=BL, lw=1.8, label="local level: median of days without dust at midday, within ±15 days")
a.plot(x.index, x.plancher, color=BL, lw=1.4, ls=":", label="local floor used for the upper limit"); c = g["2021-11-01":"2022-03-31"]; c = c[~c.poussiere]; a.plot(c.index, c.pm, "o", ms=3.6, color=BL, mfc="white", label="days without dust at midday")
a.set(ylabel="PM2.5 (µg/m³)", title="a) How the two limits are built: season 2021-22", ylim=(0, None)); a.legend(fontsize=8.2, loc="upper left")
a = ax[1]; noms = ["Nov", "Dec", "Jan", "Feb", "Mar"]
for k, m in enumerate((11, 12, 1, 2, 3)):
    lo, hi = bornes(g[mois == m]); a.bar(k, hi - lo, bottom=lo, width=0.56, color=GR); a.text(k, hi + 1.5, f"{lo:.0f}–{hi:.0f}", ha="center", fontsize=9)
lo, hi = bornes(g); a.bar(5.4, hi - lo, bottom=lo, width=0.56, color="#6d6d6d"); a.text(5.4, hi + 1.5, f"{lo:.0f}–{hi:.0f}", ha="center", fontsize=9, weight="bold")
a.set_xticks([0, 1, 2, 3, 4, 5.4], noms + ["Nov–Mar"]); a.set(ylabel="desert share of PM2.5 (%)", ylim=(0, 100), title="b) Observed range by month, 2020–2025"); fin(fig, "fig_part_desertique_observee.png")

# --- 2) pourquoi la mi-journée, et test de l'hypothèse de la borne basse
T = (S / "test_niveau_local.txt").read_text(); fr = {int(a_): int(b_) for a_, b_ in re.findall(r"(\d+)h (\d+)", T.split("\n")[0])}
fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.7), gridspec_kw={"width_ratios": [1.1, 0.9, 1.25]}); a = ax[0]
a.bar(list(fr), list(fr.values()), 0.75, color=[OR if 9 <= k <= 16 else GR for k in fr]); a.bar(0, 0, color=OR, label="hours used (09–16 UTC)"); a.bar(0, 0, color=GR, label="hours left out"); a.legend(loc="upper center"); a.set_xlim(4.4, 19.6); a.set_xticks(range(5, 20, 2))
a.set(xlabel="hour (UTC; local time is one hour later)", ylabel="reports with dust or visibility ≤ 5 km (%)", ylim=(0, 60), title="a) \"Dust\" is reported mostly at sunrise and sunset")
a = ax[1]; cl = [("clear\nall day", g.clair), ("dust only\nmorning or evening", g.matin_soir_seul), ("dust at\nmidday", P)]
for k, (n, z) in enumerate(cl): y = g.apm[z].median(); a.bar(k, y, 0.55, color=OR if k == 2 else GR if k == 1 else BL); a.text(k, y + 1.5, f"{y:.0f}\n({int(z.sum())} days)", ha="center", fontsize=9)
a.set_xticks(range(3), [n for n, _ in cl]); a.set(ylabel="median PM2.5, 14–16 UTC (µg/m³)", ylim=(0, 105), title="b) Afternoon PM2.5 by type of day")
a = ax[2]; bv = g.vs.quantile([0, 1 / 3, 2 / 3, 1]).values; gr = [("all days", g.pic.notna())] + [(f"evening wind\n{bv[i]:.1f}–{bv[i + 1]:.1f} m/s", g.cv == i + 1) for i in range(3)]
for k, (n, m) in enumerate(gr):
    for dx, sel, co in ((-0.19, ~P, BL), (0.19, P, OR)):
        z = g.pic[m & sel].dropna(); y = z.median(); a.bar(k + dx, y, 0.35, color=co); a.text(k + dx, y + 3, f"{y:.0f}\n({len(z)})", ha="center", fontsize=8.5)
a.bar(0, 0, color=BL, label="days without dust at midday"); a.bar(0, 0, color=OR, label="dust days"); a.set_xticks(range(4), [n for n, _ in gr]); a.legend(loc="upper right"); a.set(ylabel="median evening increase (µg/m³)\n19–21 h minus 14–16 h, local time", ylim=(0, 260), title="c) Evening increase, a mark of local pollution (days)"); fin(fig, "fig_test_niveau_local.png")

# --- 3) fourchette observée contre modèle
R = (S / "resultats_modele_v2.txt").read_text(); V2 = {m[1]: [float(m[k]) for k in (2, 3, 4)] for m in re.finditer(r"(F\d) : (\d+) / (\d+) / (\d+) %", R)}
V3 = [float(z) for z in re.search(r"µg/m³ = (\d+) / (\d+) / (\d+) %", R).groups()]
F = {"F1": ("F1, little dust\n6–19 Jan 2021", "2021-01-06", "2021-01-19"), "F2": ("F2, dust storms\n18–31 Mar 2021", "2021-03-18", "2021-03-31"),
     "F3": ("F3, little dust\n19 Dec 2021–1 Jan 2022", "2021-12-19", "2022-01-01"), "F5": ("F5, little dust\n9–22 Dec 2022", "2022-12-09", "2022-12-22")}
fig, a = plt.subplots(figsize=(12, 5.3)); a.bar(0, hi - lo, bottom=lo, width=0.5, color="#6d6d6d"); a.text(0, hi + 2, f"{lo:.0f}–{hi:.0f} %", ha="center", weight="bold")
err = lambda x, z, c, **k: a.errorbar(x, z[1], yerr=[[z[1] - z[0]], [z[2] - z[1]]], fmt="o", color=c, ms=7, capsize=4, **k)
for k, (n, (t, d0, d1)) in enumerate(F.items(), 1):
    l_, h_ = bornes(g[d0:d1]); a.bar(k * 1.2 - 0.2, h_ - l_, bottom=l_, width=0.36, color=GR); a.text(k * 1.2 - 0.2, h_ + 1.5, f"{l_:.0f}–{h_:.0f}", ha="center", fontsize=9); err(k * 1.2 + 0.12, V2[n], BL, mfc="white")
err(2.4 + 0.34, V3, OR); a.axhline(100, color="0.6", lw=0.9, ls="--"); a.text(5.35, 101.5, "all measured PM2.5", fontsize=8.5, color="0.4", ha="right")
a.bar(0, 0, color=GR, label="observed range, no model"); err(-9, [1, 2, 3], BL, mfc="white", label="WRF-Chem, first configuration (v2)"); err(-9, [1, 2, 3], OR, label="WRF-Chem, corrected sources, rescaled on MODIS (v3)")
a.set_xticks([0] + [1.2 * k for k in range(1, 5)], [f"Nov–Mar 2020–2025\n({len(g)} days)"] + [t for t, *_ in F.values()], fontsize=9); a.set(xlim=(-0.5, 5.4), ylim=(0, 125), ylabel="desert share of PM2.5 (%)", title="Desert share of N'Djamena PM2.5: observed range and model")
a.legend(loc="upper left", fontsize=9); fin(fig, "fig_fourchette_finale.png")

# --- 4) fenêtre F2
s = pd.read_csv(S / "serie_f2_v3.csv", index_col=0, parse_dates=True); m = s.dropna().resample("D").mean(); j = g["2021-03-18":"2021-03-31"]
fig, ax = plt.subplots(2, 1, figsize=(12.5, 7.2)); a = ax[0]; a.plot(s.index, s.pm25_mesure, color=NO, lw=1.1, label="measured PM2.5, all origins"); a.plot(s.index, s.poussiere_v3, color=OR, lw=1.6, label="WRF-Chem dust PM2.5 (v3)")
sat = s.pm25_mesure >= 985; a.plot(s.index[sat], s.pm25_mesure[sat], "v", color=NO, ms=5, label="monitor at its ceiling (985)"); a.set(ylabel="hourly PM2.5 (µg/m³)", title="a) Hour by hour (UTC)", xlim=(pd.Timestamp("2021-03-18"), pd.Timestamp("2021-04-01"))); a.legend(loc="upper left", fontsize=9)
a = ax[1]; X = j.index + 12 * H; a.bar(X, j.desert_haut - j.desert_bas, bottom=j.desert_bas, width=0.8, color=GR, label="observed desert dust, range"); a.plot(m.index + 12 * H, m.poussiere_v3, "o", color=OR, ms=7, label="WRF-Chem dust (v3), same hours")
a.set(ylabel="daily PM2.5 (µg/m³)", title="b) Day by day", xlim=(pd.Timestamp("2021-03-18"), pd.Timestamp("2021-04-01"))); a.legend(loc="upper left", fontsize=9)
import matplotlib.dates as md
for a in ax: a.xaxis.set_major_locator(md.DayLocator(interval=2)); a.xaxis.set_major_formatter(md.DateFormatter("%d %b"))
fin(fig, "fig_f2_v3_complet.png")
