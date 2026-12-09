"""BORNE HAUTE de la part désertique du PM2.5 à N'Djamena, par les seules observations (BAM + METAR) — 08/12/2026.
Idée : pour majorer la poussière, il faut MINORER la part locale. Les jours clairs (sans poussière au METAR), ce qui varie au fil
de la journée au-dessus du niveau bas du jour suit le rythme humain (pics à 7–8 h et 19 h) : c'est au moins de la pollution locale.
Le niveau bas du jour, lui, peut être n'importe quoi (on l'attribue en entier à la poussière : hypothèse la plus défavorable au local).
RÈGLES fixées AVANT de regarder les résultats :
  - jours clairs : définition de part_desertique_observee.py (visibilité ≥ 10 km ; sensibilité ≥ 8 km) ;
  - plancher local d'un jour clair = moyenne horaire du jour − 10e centile horaire du jour (variante : − minimum horaire) ;
  - plancher local mensuel = médiane des planchers des jours clairs du mois (toutes années ; ≥ 3 jours clairs, sinon médiane de la saison) ;
  - hypothèse : la part locale ne baisse pas les jours de poussière (soutenue : pic du soir 94 contre 93 µg/m³) ;
  - poussière d'un jour (tous les jours) ≤ max(0, PM2.5 du jour − plancher local du mois) ; part ≤ Σ / Σ PM2.5.
  Le plancher est volontairement bas (la pollution locale au moment du minimum n'est pas nulle) : la borne est large mais sûre.
"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]
FEN = {"F1 propre 2020-21": ("2021-01-06", "2021-01-19"), "F2 poussière 2020-21": ("2021-03-18", "2021-03-31"),
       "F3 propre 2021-22": ("2021-12-19", "2022-01-01"), "F5 propre 2022-23": ("2022-12-09", "2022-12-22")}
WRF_AERO = {"F1 propre 2020-21": (37, 46, 62), "F2 poussière 2020-21": (38, 48, 65), "F3 propre 2021-22": (75, 94, 127), "F5 propre 2022-23": (35, 44, 59)}
d = pd.read_csv(B / "synthese/part_desertique_observee_jours.csv", index_col=0, parse_dates=True)
a = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True); a = a[a.qc == 0].pm25
if a.index.tz is not None: a = a.tz_convert(None)
a.index = a.index + pd.Timedelta(hours=1)                                   # heure locale (jours locaux)
jour = a.resample("D")
stats = pd.DataFrame({"moy": jour.mean(), "p10": jour.quantile(0.10), "min": jour.min(), "n": jour.count()})
pm_loc = stats.moy
d = d.join(stats[["p10", "min"]], how="left")
d["pm_local"] = pm_loc.reindex(d.index)                                      # moyenne du jour local
L, res = ["BORNE HAUTE de la part désertique (observations seules) — plancher local = variation diurne des jours clairs"], {}
for seuil in (10, 8):
    clair = ~d.brume & (d.vis_min >= seuil)
    for bas in ("p10", "min"):
        plancher_j = (d.pm_local - d[bas])[clair]
        par_mois = plancher_j.groupby(plancher_j.index.month).agg(["median", "count"])
        saison = plancher_j.median()
        pl = d.index.month.map(lambda mo: par_mois.loc[mo, "median"] if mo in par_mois.index and par_mois.loc[mo, "count"] >= 3 else saison)
        haut = (d.pm_local - pl.values).clip(lower=0)
        cle = f"clair ≥ {seuil} km, niveau bas = {bas}"
        if seuil == 10 and bas == "p10":                                   # variante principale : enregistrée jour par jour (critère 9)
            pd.DataFrame({"pm": d.pm_local, "desert_haut": haut}).to_csv(B / "synthese/borne_haute_observee_jours.csv")
        res[cle] = {n: 100 * haut[a_:b_].sum() / d.pm_local[a_:b_].sum() for n, (a_, b_) in FEN.items()}
        res[cle]["saison"] = 100 * haut.sum() / d.pm_local.sum()
        L.append(f"\n[{cle}] {int(clair.sum())} jours clairs ; plancher local médian {saison:.0f} µg/m³ (par mois : " +
                 ", ".join(f"{mo}:{par_mois.loc[mo, 'median']:.0f}({int(par_mois.loc[mo, 'count'])})" for mo in par_mois.index) + ")")
        L.append(f"   part désertique ≤ {res[cle]['saison']:.0f} % sur la saison sèche ; " + " ; ".join(f"{n[:2]} ≤ {res[cle][n]:.0f} %" for n in FEN))
bb = pd.read_csv(B / "synthese/part_desertique_observee_jours.csv", index_col=0, parse_dates=True)
L.append("\nFourchette observée par fenêtre (borne basse de part_desertique_observee.py ; borne haute principale = clair ≥ 10 km, p10) contre WRF :")
for n, (a_, b_) in FEN.items():
    g = bb[a_:b_]; lo = 100 * g.desert_large.sum() / g.pm.sum(); hi = res["clair ≥ 10 km, niveau bas = p10"][n]
    w = WRF_AERO[n]; verdict = "WRF DANS la fourchette" if (w[2] >= lo and w[0] <= hi) else ("WRF AU-DESSUS" if w[0] > hi else "WRF EN DESSOUS")
    L.append(f"  {n:22s} observé {lo:3.0f}–{hi:3.0f} %   WRF {w[0]}–{w[2]} % (central {w[1]})   → {verdict}")
txt = "\n".join(L); print(txt); (B / "synthese/borne_haute_observee.txt").write_text(txt + "\n")

fig, ax = plt.subplots(figsize=(10, 5.2)); noms = list(FEN); x = np.arange(len(noms))
for i, n in enumerate(noms):
    g = bb[FEN[n][0]:FEN[n][1]]; lo = 100 * g.desert_large.sum() / g.pm.sum()
    his = [res[k][n] for k in res]; hi = res["clair ≥ 10 km, niveau bas = p10"][n]
    ax.bar(i - 0.17, hi - lo, 0.3, bottom=lo, color="#9a9a9a", label="observé : borne basse – borne haute" if i == 0 else None)
    ax.plot([i - 0.17] * len(his), his, "_", color="k", ms=14, label="borne haute, variantes" if i == 0 else None)
    w = WRF_AERO[n]; ax.errorbar(i + 0.17, w[1], yerr=[[w[1] - w[0]], [w[2] - w[1]]], fmt="o", color="#d4531a", ms=8, capsize=6, label="WRF (PM2.5 aérodynamique)" if i == 0 else None)
ax.axhline(100, color="0.6", lw=0.8); ax.axhline(24, color="#7b9e3a", ls="--", lw=1.1); ax.text(3.45, 26, "Bamako janv. 2009 : 24 %", ha="right", fontsize=8, color="#7b9e3a")
ax.set_xticks(x, [n.replace(" 20", "\n20") for n in noms], fontsize=9); ax.set(ylabel="part désertique du PM2.5 (%)", title="Fourchette observée de la part désertique (BAM + METAR, sans modèle) contre WRF")
ax.legend(fontsize=8, frameon=False, loc="upper left"); ax.spines[["top", "right"]].set_visible(False)
out = B / "synthese/fig_fourchette_observee.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
