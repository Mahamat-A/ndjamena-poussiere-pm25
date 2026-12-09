"""Nos fenêtres présentées comme dans la littérature, pour comparer directement.

a) Statistiques journalières à la Yarber & Jenkins (2026, JGR, Table 2) : R, MB, MFB, RMSE, MFE de la PM2.5 journalière
   à N'Djamena ; leur ligne « N'Djamena saison sèche 2021 » sert de référence (WRF-Chem GOCART 20 km, sans réglage).
   Attention : eux comparent la PM2.5 TOTALE simulée (poussière + humain EDGAR), nous la poussière seule.
b) Cycle diurne moyen à la Yarber & Jenkins (Fig. 12) : mesure contre poussière WRF, heure locale, par régime.
c) Facteur d'échelle à la Deb et al. (2026, EGUsphere, Table 2) : nuage AOD WRF contre satellite, droite par l'origine,
   facteur = 1 / pente. Eux : poussière MIDAS, AFWA 0,55 (Noah-MP) / 0,38 (CLM4), annuel, toute la ceinture de poussière.
   Nous : AOD totale MODIS × part poussière CAMS de la fenêtre, zones N'Djamena et Bodélé–Kanem.

  figure_litterature.py NOM1 [NOM2 ...]      (noms de fenêtres sous runs/, chacune déjà analysée)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyse_fenetre as af

RUNS = af.RACINE / "runs"
K, OR, BL, GR = "#222222", "#c0622b", "#1f5fa8", "#9a9a9a"
YARBER = dict(R=0.63, MB=86.2, MFB=43.3, RMSE=147.2, MFE=65.4)          # N'Djamena, saison sèche 2021, journalier
DEB_AFWA = {"Noah-MP": 0.55, "CLM4": 0.38}


def stats_jour(o, m):
    d = pd.concat([o, m], axis=1, keys=["o", "m"]).dropna()
    n = d.groupby(d.index.floor("D")).size(); j = d.groupby(d.index.floor("D")).mean()[n >= 18]
    e = j.m - j.o
    return dict(N=len(j), R=j.o.corr(j.m), MB=e.mean(), MFB=200 * (e / (j.m + j.o)).mean(),
                RMSE=np.sqrt((e ** 2).mean()), MFE=200 * (e.abs() / (j.m + j.o)).mean())


noms = sys.argv[1:]
bilan = pd.read_csv(RUNS / "bilan_fenetres.csv").set_index("fenetre")
lignes, diurne, aod = [], {}, []
for nom in noms:
    run = RUNS / nom / "wrf"
    h = pd.read_csv(run / f"analyse_{nom}.csv", index_col=0, parse_dates=True)
    debut, fin = h.index.min().normalize(), h.index.max().normalize()
    lignes.append(dict(fenetre=nom, **stats_jour(h.obs_pm25, h.wrf_pm25_pous)))
    l = h.dropna(subset=["obs_pm25"]).tz_convert(af.LOCAL)
    diurne[nom] = l.groupby(l.index.hour)[["obs_pm25", "wrf_pm25_pous"]].mean()
    md = af.modis(run, pd.date_range(debut, fin, freq="D"))
    md["fenetre"] = nom; md["part_pous"] = bilan.loc[nom, "cams_part_pous_aod"]; aod.append(md)
st = pd.DataFrame(lignes).set_index("fenetre"); aod = pd.concat(aod)
aod["modis_pous"] = aod.modis * aod.part_pous
froid = [n for n in noms if "propre" in n]; tempete = [n for n in noms if "poussiere" in n]

plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(17, 10))
gs = fig.add_gridspec(2, 3, height_ratios=[0.42, 1], hspace=0.38, wspace=0.3)

# a) tableau à la Yarber
a = fig.add_subplot(gs[0, :]); a.axis("off")
col = ["N jours", "R", "MB (µg/m³)", "MFB (%)", "RMSE (µg/m³)", "MFE (%)"]
cel = [[f"{r.N:.0f}", f"{r.R:.2f}", f"{r.MB:+.0f}", f"{r.MFB:+.0f}", f"{r.RMSE:.0f}", f"{r.MFE:.0f}"] for _, r in st.iterrows()]
cel.append(["~173", f"{YARBER['R']:.2f}", f"{YARBER['MB']:+.0f}", f"{YARBER['MFB']:+.0f}", f"{YARBER['RMSE']:.0f}", f"{YARBER['MFE']:.0f}"])
lab = [f"Fenêtre {n}  (nous, poussière seule, 9 km)" for n in st.index] + ["Yarber & Jenkins 2026 : N'Djamena, saison sèche 2021 (PM2.5 totale, 20 km)"]
t = a.table(cellText=cel, rowLabels=lab, colLabels=col, cellLoc="center", bbox=[0.36, 0.0, 0.64, 0.82])
t.auto_set_font_size(False); t.set_fontsize(10)
for k in range(len(col)):
    t[len(cel), k].set_facecolor("#f1e3d3")
t[len(cel), -1].set_facecolor("#f1e3d3")
a.set_title("a) PM2.5 journalière à N'Djamena, mêmes indicateurs que Yarber & Jenkins (2026, Table 2) — WRF brut, non corrigé\n"
            "MB = biais moyen ; MFB/MFE = biais/erreur fractionnels moyens (−200 à +200 %) ; tous positifs = surestimation", fontsize=10.5)

# b) cycles diurnes par régime
for i, (groupe, titre) in enumerate([(froid, "saison froide calme"), (tempete, "tempêtes")]):
    if not groupe:
        continue
    a = fig.add_subplot(gs[1, i]); d = sum(diurne[n] for n in groupe) / len(groupe)
    a.plot(d.index, d.obs_pm25, "o-", color=K, ms=3.5, label="mesuré (ambassade)")
    a.plot(d.index, d.wrf_pm25_pous, "o-", color=OR, ms=3.5, label="WRF poussière seule")
    for hh, c, txt in [(5, OR, "pic modèle Yarber"), (8, K, "pic mesuré Yarber")]:
        a.axvline(hh, color=c, ls=":", lw=1); a.text(hh + 0.2, a.get_ylim()[1] * 0.97, txt, fontsize=7.5, color=c, rotation=90, va="top")
    a.set(xlabel="heure locale", ylabel="PM2.5 moyenne (µg/m³)", xticks=range(0, 24, 3),
          title=f"b{i + 1}) Cycle diurne, {titre}\n({', '.join(groupe)}) — comme Yarber Fig. 12")
    a.legend(frameon=False, fontsize=8.5, loc="upper right")

# c) facteur d'échelle à la Deb
a = fig.add_subplot(gs[1, 2])
txt = []
for groupe, c, nomg in [(froid, BL, "saison froide"), (tempete, OR, "tempêtes")]:
    q = aod[aod.fenetre.isin(groupe)]
    if not len(q):
        continue
    for z, mk in [("ndjamena", "o"), ("bodele_kanem", "^")]:
        s = q[q.zone == z]; a.plot(s.modis_pous, s.wrf, mk, color=c, ms=5, alpha=0.75, mec="white", mew=0.5,
                                   label=f"{nomg}, {'N\'Djamena' if z == 'ndjamena' else 'Bodélé–Kanem'}")
    pente = (q.modis_pous * q.wrf).sum() / (q.modis_pous ** 2).sum()
    x = np.linspace(0, q.modis_pous.max() * 1.05, 10); a.plot(x, pente * x, color=c, lw=1.3)
    txt.append(f"{nomg} : pente {pente:.2f} → facteur {1 / pente:.2f}")
m = max(aod.modis_pous.max(), aod.wrf.max()) * 1.05
a.plot([0, m], [0, m], color=GR, lw=0.8, ls="--"); a.set(xlim=[0, m], ylim=[0, m])
a.text(0.03, 0.97, "\n".join(txt + [f"Deb et al. 2026, AFWA : {DEB_AFWA['Noah-MP']} (Noah-MP), {DEB_AFWA['CLM4']} (CLM4)"]),
       transform=a.transAxes, va="top", fontsize=8.5, bbox=dict(fc="white", ec="#ccc"))
a.set(xlabel="AOD poussière satellite (MODIS × part poussière CAMS)", ylabel="AOD poussière WRF (brut)",
      title="c) Facteur d'échelle comme Deb et al. (2026) :\nfacteur = 1 / pente de la droite par l'origine")
a.legend(frameon=False, fontsize=7.5, loc="lower right")

fig.suptitle("Nos fenêtres WRF-Chem (AFWA, 27/9 km, ERA5, MYNN, Noah) présentées comme dans la littérature", fontsize=12.5, y=0.99)
out = RUNS / "fig_comparaison_litterature.png"
fig.savefig(out, dpi=120, bbox_inches="tight"); print(out)
print(st.round(2).to_string())
for groupe, nomg in [(froid, "froid"), (tempete, "tempete")]:
    q = aod[aod.fenetre.isin(groupe)]
    for z in ["ndjamena", "bodele_kanem", None]:
        s = q if z is None else q[q.zone == z]
        if len(s):
            p = (s.modis_pous * s.wrf).sum() / (s.modis_pous ** 2).sum()
            print(f"{nomg:8s} {z or 'les deux':13s} n={len(s):3d} pente {p:.2f} facteur {1 / p:.2f}")
