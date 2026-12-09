"""Bilan sur toutes les fenêtres analysées (../runs/bilan_fenetres.csv, écrit par analyse_fenetre.py).
-> ../runs/fig_bilan_fenetres.png et tableau à l'écran. Fenêtres « propres » et « poussière » séparées.
  bilan_fenetres.py [FICHIER_BILAN.csv]"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "runs/bilan_fenetres.csv"
b = pd.read_csv(B).sort_values("debut")
b["type"] = np.where(b.fenetre.str.contains("pous"), "poussière", np.where(b.fenetre.str.contains("propre"), "propre", "essai"))
cols = {"obs_pm25_moy": "mesuré", "wrf_pous_pm25_moy": "WRF désert", "reste_moy": "reste", "part_desertique": "part désert",
        "r_horaire": "r horaire", "r_journalier": "r jour", "vent_biais": "biais vent", "dir_ecart_moy": "écart dir",
        "cams_pm25_moy": "CAMS PM2.5", "metar_heures_DU_HZ_SA_%": "% h DU/HZ", "modis_ndjamena_moy": "MODIS N'Dj", "wrf_ndjamena_moy": "WRF N'Dj"}
t = b.set_index("fenetre")[list(cols)].rename(columns=cols)
print(t.round(2).to_string())
print("\nMoyennes par type :"); print(b.groupby("type")[list(cols)].mean().rename(columns=cols).round(2).to_string())
K, OR, GR, BL = "#222222", "#c0622b", "#9a9a9a", "#1f5fa8"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(15, 5.2), gridspec_kw={"width_ratios": [2, 1]})
x = np.arange(len(b)); a = ax[0]
pous = b.wrf_pous_pm25_moy.clip(upper=b.obs_pm25_moy)
a.bar(x, pous, 0.6, color=OR, label="poussière désertique (WRF)")
a.bar(x, (b.obs_pm25_moy - b.wrf_pous_pm25_moy).clip(lower=0), 0.6, bottom=pous, color=GR, label="reste : routes + combustion + erreur")
a.plot(x, b.obs_pm25_moy, "_", color=K, ms=22, mew=2, label="mesuré")
a.plot(x, b.cams_pm25_moy, "o", color=BL, ms=6, label="CAMS (mêmes heures)")
for i, (p, o) in enumerate(zip(b.part_desertique, b.obs_pm25_moy)):
    a.text(i, o * 1.03, f"{100 * p:.0f} %", ha="center", fontsize=8.5)
a.set(xticks=x, ylabel="PM2.5 moyen de la fenêtre (µg/m³)", title="a) Partage par fenêtre (pourcentage : part désertique)")
a.set_xticklabels([f"{f}\n{d[:7]}" for f, d in zip(b.fenetre, b.debut)], fontsize=8, rotation=0)
a.legend(frameon=False, fontsize=8.5)
a = ax[1]
for typ, coul in [("propre", BL), ("poussière", OR), ("essai", GR)]:
    q = b[b.type == typ]
    if len(q): a.scatter(q.r_horaire, 100 * q.part_desertique, s=50, color=coul, label=typ)
a.set(xlabel="corrélation horaire WRF / mesure", ylabel="part désertique (%)", title="b) Qualité de l'horaire et part désertique"); a.legend(frameon=False)
fig.suptitle("Bilan des fenêtres WRF-Chem (AFWA, 27/9 km, MYNN, ERA5) — N'Djamena, ambassade des États-Unis", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94]); fig.savefig(B.with_name("fig_bilan_fenetres.png"), dpi=120); print("figure :", B.with_name("fig_bilan_fenetres.png"))
