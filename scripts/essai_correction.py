"""Premier essai de correction de la poussière WRF par régime (04/12/2026), sur les fenêtres terminées.

Idée : à la source (Bodélé-Kanem) WRF est presque juste ; l'erreur est sur ce qui arrive à N'Djamena.
On corrige donc la poussière WRF au sol par le rapport MODIS / WRF de l'épaisseur optique au-dessus de N'Djamena
(mêmes passages satellite, analyse.out), en supposant que l'erreur de la colonne vaut l'erreur au sol (hypothèse forte).

Deux facteurs par fenêtre :
  f_haut  = MODIS total / WRF poussière : MODIS compte aussi fumées et pollution, donc borne HAUTE de la poussière
            (et borne BASSE de la part humaine) ;
  f_centre = MODIS × (part poussière de l'AOD selon CAMS) / WRF : estimation centrale.
Deux façons de l'appliquer :
  « en échantillon » : le facteur de la fenêtre elle-même (optimiste) ;
  « sans la fenêtre » (validation croisée) : moyenne géométrique des facteurs des AUTRES fenêtres du même régime.
Part humaine = mesure − poussière corrigée.
Sorties : ../synthese/essai_correction.csv, ../synthese/fig_essai_correction.png
"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ICI = Path(__file__).resolve().parent
RUNS, OUT = ICI.parent / "runs", ICI.parent / "synthese"
OUT.mkdir(exist_ok=True)

fen = pd.read_csv(ICI.parent / "fenetres.csv")
lignes, series = [], {}
for f in fen.itertuples():
    nom = f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}"
    a, c = RUNS / nom / "wrf" / "analyse.out", RUNS / nom / "wrf" / f"analyse_{nom}.csv"
    if not (a.exists() and c.exists()):
        continue
    v = dict(l.split() for l in a.read_text().splitlines() if len(l.split()) == 2)
    v = {k: (float(x) if k not in ("fenetre", "debut", "fin") else x) for k, x in v.items()}
    s = pd.read_csv(c, index_col=0, parse_dates=True).dropna(subset=["obs_pm25"])
    series[nom] = s
    lignes.append({"fenetre": nom, "regime": "tempête" if "pous" in nom else "propre",
                   "f_haut": v["modis_ndjamena_moy"] / v["wrf_ndjamena_moy"],
                   "f_centre": v["modis_ndjamena_moy"] * v["cams_part_pous_aod"] / v["wrf_ndjamena_moy"],
                   "obs": s.obs_pm25.mean(), "wrf_brut": s.wrf_pm25_pous.mean()})
t = pd.DataFrame(lignes).set_index("fenetre")

for fac in ("f_haut", "f_centre"):
    t[f"{fac}_cv"] = [np.exp(np.log(t.loc[(t.regime == r) & (t.index != n), fac]).mean()) for n, r in t.regime.items()]

res = []
for n, r in t.iterrows():
    s = series[n]
    for fac in ("f_haut", "f_centre", "f_haut_cv", "f_centre_cv"):
        pous = s.wrf_pm25_pous * r[fac]
        hum = s.obs_pm25 - pous
        res.append({"fenetre": n, "regime": r.regime, "facteur": fac, "valeur": r[fac],
                    "obs": s.obs_pm25.mean(), "poussiere": pous.mean(), "humaine": hum.mean(),
                    "part_humaine_%": 100 * hum.mean() / s.obs_pm25.mean(),
                    "heures_negatives_%": 100 * (hum < 0).mean(),
                    "r_humaine_poussiere": hum.corr(pous)})
res = pd.DataFrame(res)
res.to_csv(OUT / "essai_correction.csv", index=False, float_format="%.3f")
pd.set_option("display.width", 200)
print(t.round(3).to_string())
print(res.round(2).to_string(index=False))

# ---- figure
K, OR, GR, BL = "#222222", "#c0622b", "#8a8a8a", "#3a6ea5"
plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8), gridspec_kw={"width_ratios": [1.6, 1.2, 1.3]})
a = ax[0]; x = np.arange(len(t)); w = 0.2
cv = res[res.facteur == "f_centre_cv"].set_index("fenetre").loc[t.index]
hi = res[res.facteur == "f_haut_cv"].set_index("fenetre").loc[t.index]
a.bar(x - 1.5 * w, t.obs, w, color=K, label="mesuré (toutes sources)")
a.bar(x - 0.5 * w, t.wrf_brut, w, color=OR, alpha=0.45, label="WRF poussière brute")
a.bar(x + 0.5 * w, cv.poussiere, w, color=OR, label="poussière corrigée (centrale, validation croisée)")
a.bar(x + 1.5 * w, cv.humaine, w, color=GR, label="part humaine = mesure − poussière corrigée")
a.scatter(x + 1.5 * w, hi.humaine, marker="_", s=120, color=K, zorder=3, label="part humaine minimale (borne haute de poussière)")
for i, n in enumerate(t.index):
    a.text(x[i] + 1.5 * w, max(cv.humaine.iloc[i], 0) + 8, f"{cv['part_humaine_%'].iloc[i]:.0f} %", ha="center", fontsize=8.5)
a.set_xticks(x); a.set_xticklabels([n.replace("_", "\n") for n in t.index], fontsize=8.5)
a.set(ylabel="PM2.5 moyen (µg/m³)", title="a) Partage après correction (facteur des autres fenêtres du même régime)")
a.legend(frameon=False, fontsize=8)
a = ax[1]
for fac, mk, lab in [("f_haut", "o", "MODIS total / WRF (borne haute)"), ("f_centre", "s", "MODIS × part poussière CAMS / WRF")]:
    a.scatter(x, t[fac], marker=mk, color=[OR if r == "tempête" else BL for r in t.regime], s=45, label=lab)
a.set_yscale("log"); a.set_xticks(x); a.set_xticklabels([n.replace("_", "\n") for n in t.index], fontsize=8.5)
a.axhline(1, color=GR, lw=0.8, ls="--")
a.set(ylabel="facteur appliqué à la poussière WRF", title="b) Facteurs de correction par fenêtre\n(orange : tempête, bleu : propre)")
a.legend(frameon=False, fontsize=8)
a = ax[2]
for n, r in t.iterrows():
    s = series[n].tz_convert("Africa/Ndjamena")
    hum = s.obs_pm25 - s.wrf_pm25_pous * r["f_centre_cv"]
    g = hum.groupby(s.index.hour).median()
    a.plot(g.index, g.values, "-", color=OR if r.regime == "tempête" else BL, lw=1.3, alpha=0.9, label=n)
a.axhline(0, color=GR, lw=0.8)
a.set(xlabel="heure locale", ylabel="part humaine (médiane, µg/m³)", xticks=range(0, 24, 3),
      title="c) Cycle diurne de la part humaine estimée\n(attendu : pics le matin et le soir, > 0)")
a.legend(frameon=False, fontsize=7.5)
fig.suptitle("Essai de correction de la poussière WRF par le rapport MODIS / WRF au-dessus de N'Djamena — fenêtres terminées",
             y=1.03, fontsize=11.5)
fig.savefig(OUT / "fig_essai_correction.png", dpi=120, bbox_inches="tight")
print(OUT / "fig_essai_correction.png")
