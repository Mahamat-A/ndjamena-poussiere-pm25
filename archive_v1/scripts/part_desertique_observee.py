"""Estimation de la part désertique du PM2.5 à N'Djamena à partir des SEULES observations (sans WRF) — 08/12/2026.
Données : PM2.5 de l'ambassade (BAM-1020, horaire, qc = 0) ; METAR/ISD de l'aéroport (64700099999, dépôt public NOAA) :
temps présent (MW1, codes OMM ww) et visibilité (VIS). Saison sèche : novembre à mars, 2020-21 à 2024-25.
RÈGLES fixées AVANT de regarder les résultats :
  - jour valide : ≥ 18 h de BAM et ≥ 6 METAR de jour (06–18 UTC) ;
  - jour « poussière » : au moins un METAR de jour avec ww de poussière — strict {06, 07, 08, 09, 30–35}, large = strict + 05 (brume sèche) —
    OU une visibilité ≤ 5 km sans précipitation ni brouillard (ww 40–99 hors 30–35) ;
  - jour « clair » : aucun ww de poussière ni de brume (04–09, 30–35) et toutes les visibilités de jour ≥ 10 km ;
  - niveau local d'un jour = médiane du PM2.5 des jours clairs à ± 15 jours (≥ 3 jours clairs), sinon médiane des jours clairs du même mois toutes années ;
  - poussière désertique du jour = max(0, PM2.5 − niveau local) ; part = Σ poussière / Σ PM2.5.
  - C'est une BORNE BASSE : les jours clairs contiennent aussi un fond de poussière, compté ici comme « local ».
Contrôle de l'hypothèse « niveau local inchangé les jours de poussière » : amplitude du pic humain du soir (19–21 h locales moins 14–16 h)
comparée entre jours clairs et jours de poussière.
"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]
FEN = {"F1 propre 2020-21": ("2021-01-06", "2021-01-19"), "F2 poussière 2020-21": ("2021-03-18", "2021-03-31"),
       "F3 propre 2021-22": ("2021-12-19", "2022-01-01"), "F5 propre 2022-23": ("2022-12-09", "2022-12-22")}
WRF_AERO = {"F1 propre 2020-21": (37, 46, 62), "F2 poussière 2020-21": (38, 48, 65), "F3 propre 2021-22": (75, 94, 127), "F5 propre 2022-23": (35, 44, 59)}
STRICT = {6, 7, 8, 9, 30, 31, 32, 33, 34, 35}; LARGE = STRICT | {5}; BRUME = {4, 5} | STRICT

m = pd.concat([pd.read_csv(f, low_memory=False, usecols=lambda c: c in ("DATE", "VIS", "MW1", "MW2", "REPORT_TYPE"))
               for f in sorted((B / "donnees/isd/ndjamena_complet").glob("20*.csv"))])
m["t"] = pd.to_datetime(m.DATE); m = m.drop_duplicates("t").set_index("t").sort_index()
vis = pd.to_numeric(m.VIS.astype(str).str.split(",").str[0], errors="coerce"); m["vis_km"] = vis.where(vis < 999999) / 1000
ww = lambda s: pd.to_numeric(s.astype(str).str.split(",").str[0], errors="coerce")
m["ww"] = ww(m.MW1); m["ww2"] = ww(m.MW2) if "MW2" in m else np.nan
jour = m[(m.index.hour >= 6) & (m.index.hour <= 18)]
codes = lambda S: jour.ww.isin(S) | jour.ww2.isin(S)
pluie = (jour.ww.between(40, 99) & ~jour.ww.isin(STRICT))
d = pd.DataFrame({"n_metar": jour.vis_km.resample("D").count(),
                  "pous_strict": codes(STRICT).astype(int).resample("D").max().astype(bool), "pous_large": codes(LARGE).astype(int).resample("D").max().astype(bool),
                  "brume": codes(BRUME).astype(int).resample("D").max().astype(bool), "vis_min": jour.vis_km.resample("D").min(),
                  "vis_basse": ((jour.vis_km <= 5) & ~pluie).astype(int).resample("D").max().astype(bool)})
a = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True); a = a[a.qc == 0].pm25
if a.index.tz is not None: a = a.tz_convert(None)
d["pm"] = a.resample("D").mean(); d["n_pm"] = a.resample("D").count()
loc = a.copy(); loc.index = loc.index + pd.Timedelta(hours=1)          # heure locale
soir = loc[(loc.index.hour >= 19) & (loc.index.hour <= 21)].resample("D").mean() - loc[(loc.index.hour >= 14) & (loc.index.hour <= 16)].resample("D").mean()
d["pic_soir"] = soir.reindex(d.index)
d = d[(d.index.month.isin([11, 12, 1, 2, 3])) & (d.n_pm >= 18) & (d.n_metar >= 6)]
d["clair"] = ~d.brume & (d.vis_min >= 10)
res, L = {}, ["Part désertique du PM2.5 à N'Djamena estimée par les observations seules (borne basse), saison sèche nov.–mars"]
L.append(f"jours valides {len(d)} ; clairs {int(d.clair.sum())} ; poussière (strict) {int((d.pous_strict | d.vis_basse).sum())} ; poussière (large) {int((d.pous_large | d.vis_basse).sum())}")
for var in ("strict", "large"):
    pous = d[f"pous_{var}"] | d.vis_basse
    base = []
    for t in d.index:
        c = d[d.clair & (abs((d.index - t).days) <= 15)].pm
        base.append(c.median() if len(c) >= 3 else d[d.clair & (d.index.month == t.month)].pm.median())
    d[f"local_{var}"] = base
    d[f"desert_{var}"] = np.where(pous, (d.pm - d[f"local_{var}"]).clip(lower=0), 0.0)
    res[var] = d[f"desert_{var}"].sum() / d.pm.sum()
    L.append(f"\n[{var}] part désertique globale (borne basse) : {100 * res[var]:.0f} %")
    for s in range(2020, 2025):
        g = d[(d.index >= f"{s}-11-01") & (d.index <= f"{s + 1}-03-31")]
        if len(g): L.append(f"   saison {s}-{str(s + 1)[2:]} : {100 * g[f'desert_{var}'].sum() / g.pm.sum():3.0f} %  ({len(g)} jours, PM2.5 moyen {g.pm.mean():.0f})")
    for mo, lab in ((12, "déc"), (1, "janv"), (2, "fév"), (3, "mars"), (11, "nov")):
        g = d[d.index.month == mo]; L.append(f"   mois {lab:4s} : {100 * g[f'desert_{var}'].sum() / g.pm.sum():3.0f} %  (niveau local médian {g[f'local_{var}'].median():.0f} µg/m³)")
L.append("\nFenêtres WRF : observé (borne basse, strict / large)  —  WRF PM2.5 aérodynamique (bas / central / haut)")
for nom, (deb, fin) in FEN.items():
    g = d[(d.index >= deb) & (d.index <= fin)]
    if len(g):
        o1, o2 = (100 * g[f"desert_{v}"].sum() / g.pm.sum() for v in ("strict", "large"))
        L.append(f"  {nom:22s} observé ≥ {o1:3.0f} % / ≥ {o2:3.0f} %   ({len(g)} jours, {int((g.pous_large | g.vis_basse).sum())} de poussière, {int(g.clair.sum())} clairs)  —  WRF {WRF_AERO[nom][0]} / {WRF_AERO[nom][1]} / {WRF_AERO[nom][2]} %")
pc, pp = d[d.clair].pic_soir.median(), d[d.pous_large | d.vis_basse].pic_soir.median()
L.append(f"\nContrôle : pic du soir (19–21 h moins 14–16 h, médiane) jours clairs {pc:.0f} µg/m³, jours de poussière {pp:.0f} µg/m³")
L.append("Référence extérieure : Bamako, janvier 2009, poussière crustale 24 % du PM2.5 (Doumbia et al. 2023, Atmosphere 14, 684).")
txt = "\n".join(L); print(txt); (B / "synthese/part_desertique_observee.txt").write_text(txt + "\n"); d.to_csv(B / "synthese/part_desertique_observee_jours.csv")

fig, ax = plt.subplots(1, 2, figsize=(16, 5.2))
g = d[(d.index >= "2021-11-01") & (d.index <= "2022-03-31")]
ax[0].plot(g.index, g.pm, color="#222222", lw=1.2, label="measured PM2.5 (daily)")
ax[0].plot(g.index, g.local_large, color="#2b6cb0", lw=2, label="local level (median of clear days within ±15 d)")
ax[0].fill_between(g.index, g.local_large, g.local_large + g.desert_large, color="#d4531a", alpha=0.45, label="desert dust (dust days)")
ax[0].scatter(g.index[g.clair], g.pm[g.clair], s=12, color="#2b6cb0", zorder=3, label="clear days")
ax[0].set(ylabel="µg/m³", title="a) Example: 2021-22 season"); ax[0].legend(fontsize=8, frameon=False); ax[0].spines[["top", "right"]].set_visible(False)
def en(s):   # textes de la figure en anglais
    for a_, b_ in (("lac Tchad", "Lake Chad"), ("Niger oriental", "eastern Niger"), ("propre", "clean"),
                   ("poussière", "dust"), ("poussiere", "dust"), ("tempête", "dust")):
        s = s.replace(a_, b_)
    return s
noms = list(FEN); x = np.arange(len(noms))
obs = [100 * d[(d.index >= FEN[n][0]) & (d.index <= FEN[n][1])].desert_large.sum() / d[(d.index >= FEN[n][0]) & (d.index <= FEN[n][1])].pm.sum() for n in noms]
ax[1].bar(x - 0.2, obs, 0.35, color="#222222", label="observed (lower bound)")
ax[1].errorbar(x + 0.2, [WRF_AERO[n][1] for n in noms], yerr=[[WRF_AERO[n][1] - WRF_AERO[n][0] for n in noms], [WRF_AERO[n][2] - WRF_AERO[n][1] for n in noms]],
               fmt="o", color="#d4531a", ms=8, capsize=6, label="WRF v2 (aerodynamic PM2.5, low–high)")
ax[1].axhline(24, color="#7b9e3a", ls="--", lw=1.2); ax[1].text(3.4, 26, "Bamako Jan. 2009: 24 %", ha="right", fontsize=8, color="#7b9e3a")
ax[1].set_xticks(x, [en(n).replace(" 20", "\n20") for n in noms], fontsize=8.5); ax[1].set(ylabel="desert share of PM2.5 (%)", title="b) Observed (no model) vs WRF v2, by window")
ax[1].legend(fontsize=8, frameon=False); ax[1].spines[["top", "right"]].set_visible(False)
fig.suptitle("Desert share of N'Djamena PM2.5: estimate from observations alone (BAM + METAR)", fontsize=11.5)
out = B / "synthese/fig_part_desertique_observee.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
