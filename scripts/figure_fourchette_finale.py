"""Figure finale : part désertique du PM2.5 de N'Djamena, fourchette observée (sans modèle) contre WRF-Chem — 09/12/2026.
Lit les fiches critere9.md des calculs (aucun chiffre recopié à la main) :
  - saison sèche entière : borne basse (part_desertique_observee.txt) et borne haute (borne_haute_observee.txt, variante principale) ;
  - v2 (avant correction de β et de la carte) : F1, F2, F3, F5 ;
  - v3 (configuration finale) : F2, ramenée de α_essai à α_final par proportion (traceur passif) ; v3 + vent rappelé vers ERA5 : F2.
  figure_fourchette_finale.py  ->  synthese/fig_fourchette_finale.png
"""
import re
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]


def c9(f, fac=1.0):
    t = f.read_text()
    o = [float(x) for x in re.search(r"Fourchette observée[^:]*:\s*([\d.]+)\s*–\s*([\d.]+)", t).groups()]
    w = [fac * float(x) for x in re.search(r"Fourchette WRF[^:]*:\s*([\d.]+)\s*/\s*([\d.]+)\s*/\s*([\d.]+)", t).groups()]
    return o, w


fac = float((B / "synthese/alpha_final.txt").read_text().split()[0]) / float((B / "synthese/alpha_essai.txt").read_text().split()[0])
V2 = {"F1": B / "runs_v2/2020-21_propre/wrf/critere9.md", "F2": B / "runs_v2/2020-21_poussiere/wrf/critere9.md",
      "F3": B / "runs_v2/2021-22_propre/wrf/critere9.md", "F5": B / "tests/2022-23_propre_A300_veg/wrf/critere9.md"}
NOMS = {"F1": "F1 clean\n06–19/01/2021", "F2": "F2 dust\n18–31/03/2021", "F3": "F3 clean\n19/12/21–01/01/22", "F5": "F5 clean\n09–22/12/2022"}
bas = float(re.search(r"\[strict\] part désertique globale \(borne basse\) : (\d+)", (B / "synthese/part_desertique_observee.txt").read_text()).group(1))
haut = float(re.search(r"\[clair ≥ 10 km, niveau bas = p10\].*?part désertique ≤ (\d+) %", (B / "synthese/borne_haute_observee.txt").read_text(), re.S).group(1))

fig, ax = plt.subplots(figsize=(12, 5.6))
G = "#9a9a9a"; C2, C3, CN = "#b8b8b8", "#d4531a", "#1f5fa8"
x0 = 0
ax.bar(x0, haut - bas, bottom=bas, width=0.55, color=G, zorder=2)
ax.text(x0, haut + 2, f"{bas:.0f}–{haut:.0f} %", ha="center", fontsize=9)
pos = {"F1": 1.4, "F2": 2.6, "F3": 3.8, "F5": 5.0}
for k, f in V2.items():
    o, w = c9(f); x = pos[k]
    ax.bar(x - 0.22, o[1] - o[0], bottom=o[0], width=0.38, color=G, zorder=2)
    ax.errorbar(x + 0.12, w[1], yerr=[[w[1] - w[0]], [w[2] - w[1]]], fmt="o", color="#6d6d6d", mfc="white", ms=7, capsize=4, zorder=3)
o3, w3 = c9(B / "runs_v3/2020-21_poussiere/wrf/critere9.md", fac)
on, wn = c9(B / "runs_v3/2020-21_poussiere/wrf_nudging/critere9.md")
for w, dx, c, m in ((w3, 0.28, C3, "o"), (wn, 0.44, CN, "s")):
    ax.errorbar(pos["F2"] + dx, w[1], yerr=[[w[1] - w[0]], [w[2] - w[1]]], fmt=m, color=c, ms=7, capsize=4, zorder=3)
ax.axhline(24, color="#7a9a3a", ls="--", lw=1, zorder=1); ax.text(0.75, 25, "Bamako, Jan. 2009: crustal dust 24 %", fontsize=7.5, color="#5d7a26", va="bottom", ha="center")
ax.axhline(100, color="0.7", lw=0.8, zorder=1); ax.text(5.55, 101, "= all measured PM2.5", fontsize=7.5, color="0.45", va="bottom", ha="right")
h = [plt.Rectangle((0, 0), 1, 1, color=G),
     ax.errorbar([], [], yerr=[], fmt="o", color="#6d6d6d", mfc="white", capsize=4),
     ax.errorbar([], [], yerr=[], fmt="o", color=C3, capsize=4), ax.errorbar([], [], yerr=[], fmt="s", color=CN, capsize=4)]
ax.legend(h, ["observed, without model (lower – upper bound)", "WRF-Chem before correction (v2)",
              "WRF-Chem corrected (v3)", "WRF-Chem corrected + winds nudged to ERA5"], fontsize=8.5, frameon=False, loc="upper left")
ax.set_xticks([x0] + list(pos.values()), ["dry season\nNov.–Mar. 2020–2025\n(649 days)"] + [NOMS[k] for k in pos], fontsize=8.5)
ax.set_ylim(0, 135); ax.set_xlim(-0.6, 5.7); ax.set_ylabel("desert share of PM2.5 (%)\nmodel: low / central / high (aerodynamic cut-off)")
ax.set_title("Desert dust share of N'Djamena PM2.5: observations vs model", fontsize=11)
ax.spines[["top", "right"]].set_visible(False)
out = B / "synthese/fig_fourchette_finale.png"; fig.tight_layout(); fig.savefig(out, dpi=110, bbox_inches="tight"); print(out)
print("v3 F2", [round(v) for v in w3], "nudging", [round(v) for v in wn], "saison", bas, haut)
