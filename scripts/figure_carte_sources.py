"""Figure de la carte des sources (règle B, SEVIRI 9 h UTC) avec des classes nettes — 09/12/2026.
Relit les poids enregistrés par construire_carte_seviri_B.py (synthese/poids_erod_seviri_d01.npy) et l'EROD de Ginoux du d01
(wrfinput de F3, 3 classes sommées) ; ne recalcule rien. Règles des cartes : une seule teinte, rien de coloré sous la 1re classe.
  figure_carte_sources.py  ->  synthese/fig_carte_seviri_B.png
"""
from pathlib import Path
import numpy as np, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm

B = Path(__file__).resolve().parents[1]
with netCDF4.Dataset(B / "runs_v2/2021-22_propre/wrf/wrfinput_d01") as d:
    la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0]); erod = np.asarray(d["EROD"][0]).sum(0)
w = np.load(B / "synthese/poids_erod_seviri_d01.npy")
assert w.shape == erod.shape
REG = {"Bodélé": (16, 17.8, 16.5, 19), "Djourab": (17.8, 20, 17, 21), "Kanem": (13, 16, 14, 18), "bande du trajet": (14.1, 16.1, 16.2, 18.0)}
bornes = [0.1, 0.2, 0.4, 0.6, 0.8, 1.0001]
cm = plt.get_cmap("Oranges", len(bornes) - 1); norm = BoundaryNorm(bornes, cm.N)
fig, ax = plt.subplots(1, 3, figsize=(17, 5.4))
for a, (Z, t) in zip(ax, ((erod, "a) Érodabilité de Ginoux (EROD)"), (w, "b) Poids SEVIRI 9 h UTC (fréquence / Bodélé)"),
                          (erod * w, "c) Carte retenue : EROD × poids"))):
    pc = a.pcolormesh(lo, la, np.ma.masked_less(Z, bornes[0]), cmap=cm, norm=norm, shading="auto")
    for nom, (p, q, x0, x1) in REG.items():
        a.add_patch(plt.Rectangle((x0, p), x1 - x0, q - p, fill=False, ec="k", lw=0.8, ls="--"))
        a.text(*((x0, p - 0.15) if nom == "Kanem" else (x1 + 0.15, q - 0.1)), nom, fontsize=7.5, va="top")
    a.plot(15.05, 12.13, "k*", ms=9); a.text(15.25, 12.0, "N'Djamena", fontsize=8, va="top")
    a.set(xlim=(8, 26), ylim=(10, 23), title=t, aspect="equal"); a.spines[["top", "right"]].set_visible(False)
cb = fig.colorbar(pc, ax=ax, orientation="horizontal", fraction=0.05, pad=0.1, ticks=[0.1, 0.2, 0.4, 0.6, 0.8, 1.0])
cb.set_label("valeur (sans unité, 0 à 1) ; rien de coloré sous 0,1 (le poids minimal vaut 0,05)")
fig.suptitle("Carte des sources de poussière : l'érodabilité seule ne distingue pas Bodélé ; les poids SEVIRI la recentrent", fontsize=11.5)
out = B / "synthese/fig_carte_seviri_B.png"; fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
