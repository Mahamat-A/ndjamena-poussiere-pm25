"""PM2.5 poussière de WRF comparable au BAM-1020 (coupure à 2,5 µm AÉRODYNAMIQUE) — 08/12/2026.
Avant : DUST_1 + 0,286·DUST_2 (extraire_serie.py), coupure à 2,5 µm GÉOMÉTRIQUE (WRF lui-même : 0,380·DUST_2).
Diamètre aérodynamique ≈ diamètre géométrique × √(ρp / χ) (ρp = 2,5 g/cm³ pour la classe 1, χ facteur de forme 1,0–1,4 ;
correction de glissement négligée, < 3 %) → coupure géométrique 1,58–1,87 µm : à l'intérieur de la classe 1 (diamètre 0,2–2 µm),
la classe 2 (2–3,6 µm) ne compte plus. Part de la classe 1 sous la coupure :
  bas = 0,57 (distribution de Kok 2011, χ = 1) ; central = 0,72 (Kok, χ = 1,2) ; haut = 0,86 (Kok, χ = 1,4) ; avant le 22/12/2026 : 0,97, distribution uniforme en ln D, incohérente avec l'optique.
Recalcule les critères 5 et 8a sur F1, F2, F3, F5. Aucune nouvelle simulation.
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]
RUNS = {"F1 propre 2020-21": (B / "runs_v2/2020-21_propre/wrf", "2020-21_propre", "2021-01-06", "2021-01-19"),
        "F2 poussière 2020-21": (B / "runs_v2/2020-21_poussiere/wrf", "2020-21_poussiere", "2021-03-18", "2021-03-31"),
        "F3 propre 2021-22": (B / "runs_v2/2021-22_propre/wrf", "2021-22_propre", "2021-12-19", "2022-01-01"),
        "F5 propre 2022-23": (B / "tests/2022-23_propre_A300_veg/wrf", "2022-23_propre_A300_veg", "2022-12-09", "2022-12-22")}
F = {"bas": 0.57, "central": 0.72, "haut": 0.86}; ND = (12.1348, 15.0557)
L, series = [], {}
for nom, (run, tag, deb, fin) in RUNS.items():
    rows = []
    for f in sorted(glob.glob(str(run / "wrfout_d02_*"))):
        with netCDF4.Dataset(f) as d:
            la, lo = d["XLAT"][0], d["XLONG"][0]; j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape)
            for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                P = d["P"][k, 0, j, i] + d["PB"][k, 0, j, i]; T = (d["T"][k, 0, j, i] + 300) * (P / 1e5) ** 0.2857
                rho = P / (287.0 * T * (1 + 0.61 * d["QVAPOR"][k, 0, j, i]))
                rows.append({"t": pd.Timestamp(t.replace("_", " "), tz="UTC"), "d1": float(d["DUST_1"][k, 0, j, i] * rho), "d2": float(d["DUST_2"][k, 0, j, i] * rho)})
    s = pd.DataFrame(rows).drop_duplicates("t").set_index("t")
    h = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True); h = h[(h.qc == 0) & ~h.index.duplicated()]   # corrected clock (22/12/2026), hours without flag
    s["obs"] = h.pm25.reindex(s.index); s = s[(s.index >= pd.Timestamp(deb, tz="UTC")) & (s.index < pd.Timestamp(fin, tz="UTC") + pd.Timedelta(days=1))]
    s["ancien"] = s.d1 + 0.286 * s.d2
    for k_, f_ in F.items(): s[k_] = f_ * s.d1
    m = s.dropna(subset=["obs"]); series[nom] = m
    jd = m.resample("D").mean().dropna(); med = jd.obs.median(); fond, epi = jd[jd.obs <= med], jd[jd.obs > med]
    L.append(f"\n{nom} : mesure {m.obs.mean():.0f} µg/m³ ; part de DUST_2 dans l'ancien calcul {100 * (0.286 * m.d2).mean() / m.ancien.mean():.0f} %")
    w_ = (m.d1 + 0.380 * m.d2).mean(); L.append("  PM2.5 de WRF-Chem (DUST_1 + 0,380·DUST_2) / coupure aérodynamique : " + " / ".join(f"×{w_ / m[k_].mean():.2f}" for k_ in ("haut", "central", "bas")))
    for k_ in ["ancien", "bas", "central", "haut"]:
        r5 = m[k_].mean() / m.obs.mean(); rf, re = fond[k_].mean() / fond.obs.mean(), epi[k_].mean() / epi.obs.mean()
        L.append(f"  {k_:8s} WRF {m[k_].mean():5.0f}  critère 5 ×{r5:.2f} {'RÉUSSI' if r5 <= 1 else 'ÉCHEC'}  |  8a fond ×{rf:.2f}, épisodes ×{re:.2f} "
                 f"{'(a) RÉUSSI' if max(rf, re) <= 1 else '(a) ÉCHEC'}  |  part désertique apparente {100 * r5:.0f} %")
txt = "PM2.5 poussière WRF à coupure aérodynamique (part de la classe 1 : bas 0,57 / central 0,72 / haut 0,86 ; classe 2 exclue)" + "\n".join(L)
print(txt); (B / "synthese/pm25_aerodynamique.txt").write_text(txt + "\n")

def en(s):   # textes de la figure en anglais
    for a_, b_ in (("lac Tchad", "Lake Chad"), ("Niger oriental", "eastern Niger"), ("propre", "little dust"),
                   ("poussière", "storms"), ("poussiere", "storms"), ("tempête", "storms")):
        s = s.replace(a_, b_)
    return s
fig, ax = plt.subplots(1, 2, figsize=(15, 5))
noms = list(series); x = np.arange(len(noms))
for k_, c, dx in (("ancien", "#9a9a9a", -0.3), ("bas", "#f0a35e", -0.1), ("central", "#d4531a", 0.1), ("haut", "#8c2d04", 0.3)):
    ax[0].bar(x + dx, [series[n][k_].mean() / series[n].obs.mean() for n in noms], 0.2, color=c, label={"ancien": "old calculation (2.5 µm geometric)", "bas": "aerodynamic, low", "central": "aerodynamic, central", "haut": "aerodynamic, high"}[k_])
ax[0].axhline(1, color="k", lw=0.9, ls="--"); ax[0].text(3.45, 1.03, "= total measured (criterion 5)", ha="right", fontsize=8)
ax[0].set_xticks(x, [en(n).replace(" 20", "\n20") for n in noms], fontsize=8.5); ax[0].set(ylabel="WRF dust PM2.5 / measured PM2.5", title="a) Criterion 5 depending on the PM2.5 definition")
ax[0].legend(fontsize=8, frameon=False); ax[0].spines[["top", "right"]].set_visible(False)
m = series["F3 propre 2021-22"].resample("D").mean()
ax[1].plot(m.index, m.obs, "k-o", ms=4, label="measured (BAM, total)"); ax[1].plot(m.index, m.ancien, color="#9a9a9a", lw=2, label="WRF, old calculation")
ax[1].fill_between(m.index, m.bas, m.haut, color="#d4531a", alpha=0.3, label="WRF, aerodynamic (low–high)"); ax[1].plot(m.index, m.central, color="#d4531a", lw=2)
import matplotlib.dates as md
ax[1].xaxis.set_major_locator(md.DayLocator(interval=2)); ax[1].xaxis.set_major_formatter(md.DateFormatter("%d %b")); ax[1].set(ylabel="daily PM2.5 (µg/m³)", title="b) F3 (2021-22, little dust), day by day"); ax[1].legend(fontsize=8, frameon=False); ax[1].spines[["top", "right"]].set_visible(False)
fig.suptitle("WRF dust PM2.5 measured like the BAM (2.5 µm aerodynamic cut-off)", fontsize=11.5)
out = B / "synthese/fig_pm25_aerodynamique.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
