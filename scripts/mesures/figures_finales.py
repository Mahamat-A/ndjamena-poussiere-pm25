"""Figures sur la série finale (qc = 0) : 1) mesures seules ; 2) CAMS face aux mesures."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from analyse_finale import serie, cams, type_j, SECHE
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
BLEU, ORANGE, GRIS = "#1f5fa8", "#c0622b", "#9a9a9a"
h = serie()
j = h.resample("D").agg(["mean", "count"]); dj = j["mean"].where(j["count"] >= 18)
loc = h.dropna().tz_convert("Africa/Ndjamena"); sec = loc.index.month.isin(SECHE)

fig, ax = plt.subplots(2, 2, figsize=(13, 8.5))
a = ax[0, 0]
a.plot(dj.index, dj, lw=0.6, color=BLEU)
a.plot(dj.index, dj.rolling(30, min_periods=10, center=True).mean(), lw=1.6, color="k", label="moyenne glissante 30 j")
a.axhline(15, color=ORANGE, lw=1, ls="--", label="OMS 24 h (15 µg/m³)")
a.set(ylabel="PM2.5 journalier (µg/m³)", title="a) Série journalière (jours ≥ 18 h mesurées)"); a.legend(frameon=False, loc="upper left")
a = ax[0, 1]
djm = dj.dropna(); data = [djm[djm.index.month == k].values for k in range(1, 13)]
bp = a.boxplot(data, tick_labels=list("JFMAMJJASOND"), showfliers=False, patch_artist=True, widths=0.6)
for p in bp["boxes"]: p.set(facecolor="#c9d9ee", edgecolor=BLEU)
for l in bp["medians"]: l.set(color="k")
for i, d in enumerate(data): a.text(i + 1, a.get_ylim()[1] * 0.97, str(len(d)), ha="center", fontsize=8, color=GRIS)
a.axhline(15, color=ORANGE, lw=1, ls="--"); a.set(ylabel="PM2.5 journalier (µg/m³)", title="b) Saisonnalité (nombre de jours en gris)")
a = ax[1, 0]
for msk, nom, col in [(sec, "saison sèche (nov–avr)", ORANGE), (~sec, "saison des pluies (mai–oct)", BLEU)]:
    g = loc[msk].groupby(loc[msk].index.hour)
    a.fill_between(range(24), g.quantile(0.25), g.quantile(0.75), color=col, alpha=0.15)
    a.plot(range(24), g.median(), color=col, lw=2, label=nom)
a.axvspan(12.5, 16.5, color=GRIS, alpha=0.12); a.text(14.5, a.get_ylim()[1] * 0.92, "après-midi\n(couche mélangée)", ha="center", fontsize=8, color="#555")
a.set(xlabel="heure locale", ylabel="PM2.5 horaire (µg/m³)", xticks=range(0, 24, 3), title="c) Cycle diurne (médiane et quartiles)"); a.legend(frameon=False, loc="upper left")
a = ax[1, 1]
djl = loc.resample("D").agg(["mean", "count"]); djl = djl["mean"].where(djl["count"] >= 18).dropna()
for msk, nom, col, dx in [(djl.index.month.isin(SECHE), "saison sèche", ORANGE, -0.2), (~djl.index.month.isin(SECHE), "saison des pluies", BLEU, 0.2)]:
    g = djl[msk].groupby(djl[msk].index.dayofweek); mm, se = g.mean(), g.std() / np.sqrt(g.count())
    a.bar(np.arange(7) + dx, mm, 0.38, color=col, alpha=0.85, label=nom)
    a.errorbar(np.arange(7) + dx, mm, yerr=se, fmt="none", ecolor="k", lw=0.8, capsize=2)
a.set(xticks=range(7), xticklabels=["lun", "mar", "mer", "jeu", "ven", "sam", "dim"], ylabel="PM2.5 journalier moyen (µg/m³)",
      title="d) Jour de la semaine (± erreur type)"); a.legend(frameon=False)
fig.suptitle("PM2.5 mesuré à l'ambassade des États-Unis, N'Djamena — août 2020 à mars 2025 (OpenAQ + archive AirNow)", fontsize=12)
fig.text(0.01, 0.005, "Série finale : 86 % des heures, 1 435 jours valides, contrôle qualité appliqué (saturation, valeurs bloquées, pics isolés, "
         "invalides officiels 2021). Moyenne mensuelle équilibrée ≈ 88 µg/m³ (OMS annuel : 5).", fontsize=8.5, color="#444")
fig.tight_layout(rect=[0, 0.02, 1, 0.96]); fig.savefig("ndjamena_pm25_finale.png", dpi=130)

o3 = h.rolling("3h", center=True, min_periods=2).mean().reindex(cams.index)
d = pd.DataFrame({"obs": o3, "cams": cams}).dropna(); d["hl"] = (d.index.hour + 1) % 24
d["seche"] = d.index.month.isin(SECHE)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
a = ax[0]
J = d[["obs", "cams"]].resample("D").agg(["mean", "count"])
J = pd.DataFrame({k: J[(k, "mean")].where(J[(k, "count")] >= 6) for k in ["obs", "cams"]})  # ≥ 6 pas de 3 h sur 8
a.plot(J.index, J.obs.rolling(15, min_periods=8, center=True).mean(), color="k", lw=1.5, label="mesuré (ambassade)")
a.plot(J.index, J.cams.rolling(15, min_periods=8, center=True).mean(), color=ORANGE, lw=1.5, label="CAMS EAC4 (mêmes heures)")
a.set(ylabel="PM2.5 (µg/m³), moyenne glissante 15 jours", title="a) Mesure et CAMS"); a.legend(frameon=False)
a = ax[1]
dj3 = d[d.seche].resample("D").mean().dropna(); dj3["type"] = type_j.reindex(dj3.index).values
for typ, col, lab in [("sans poussière", BLEU, "sans poussière à l'aéroport"), ("intermédiaire", GRIS, "intermédiaire"), ("poussière", ORANGE, "poussière ≥ 6 h (DU/HZ)")]:
    g = dj3[dj3.type == typ]
    a.scatter(g.cams, g.obs, s=9, color=col, alpha=0.6, label=f"{lab} (n={len(g)}, r={g.obs.corr(g.cams):.2f})")
a.plot([5, 1000], [5, 1000], "k--", lw=0.8)
a.set(xscale="log", yscale="log", xlim=[5, 1000], ylim=[5, 1000], xlabel="CAMS PM2.5 journalier (µg/m³)", ylabel="PM2.5 mesuré journalier (µg/m³)",
      title="b) Saison sèche, jour par jour"); a.legend(frameon=False, fontsize=8, loc="upper left")
a = ax[2]
s = d[d.seche]; ob = s.groupby("hl").obs.median(); cm = s.groupby("hl").cams.median()
a.plot(ob.index, ob, "o-", color="k", label="mesuré"); a.plot(cm.index, cm, "o-", color=ORANGE, label="CAMS")
a.axvspan(12.5, 16.5, color=GRIS, alpha=0.12)
for hh in ob.index: a.text(hh, max(ob[hh], cm[hh]) + 6, f"{100*(cm[hh]/ob[hh]-1):+.0f} %", ha="center", fontsize=8, color="#555")
a.set(xticks=list(ob.index), xlabel="heure locale (pas de 3 h de CAMS)", ylabel="PM2.5 médian (µg/m³)", title="c) Cycle diurne, saison sèche (écart CAMS en %)")
a.legend(frameon=False, loc="upper left")
fig.suptitle("N'Djamena : CAMS EAC4 face aux mesures de l'ambassade (série finale, 2020–2025)", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94]); fig.savefig("ndjamena_cams_finale.png", dpi=130)
print("ok")
