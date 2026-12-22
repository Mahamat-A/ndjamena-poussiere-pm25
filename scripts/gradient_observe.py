"""Gradient RÉEL Bodélé → N'Djamena, observations seules (04/12/2026) : MODIS Deep Blue (10 fenêtres) + vent NOAA ISD.

1. MODIS : épaisseur optique moyenne (Terra + Aqua, jours d'analyse) le long de TROIS axes partant de Bodélé (17,0 N ; 18,0 E) :
   vers N'Djamena (12,13 N ; 15,05 E), vers le lac Tchad (13,3 N ; 14,0 E), vers le Niger oriental (14,0 N ; 11,0 E).
   Si la baisse est bien plus faible vers le lac / le Niger que vers N'Djamena, le panache ne va pas vers N'Djamena
   (géométrie), plutôt qu'il ne « disparaît » en route. Baisse = moyenne des 6 premiers points / 6 derniers (≈ 50 km).
2. ISD : vent à Faya-Largeau (près de Bodélé) et à N'Djamena : vitesse, secteur dominant, cycle diurne (heure locale = UTC+1).
Sorties : ../synthese/gradient_observe.csv, ../synthese/vent_isd.csv, ../synthese/fig_gradient_observe.png
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
from scipy.interpolate import RegularGridInterpolator
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent))
import modis_gibs as mg

ICI = Path(__file__).resolve().parent; RAC = ICI.parent; OUT = RAC / "synthese"
BOD = (17.0, 18.0)
AXES = {"N'Djamena": (12.13, 15.05), "lac Tchad": (13.3, 14.0), "Niger oriental": (14.0, 11.0)}
fen = pd.read_csv(RAC / "donnees/fenetres.csv"); tab = mg.table()
lignes, profils = [], {}
for f in fen.itertuples():
    nom = f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}"
    acc = n = None
    for j in pd.date_range(f.debut, f.fin, freq="D"):
        for sat in ("Terra", "Aqua"):
            p = mg.DOS / f"{sat}_DB_{j:%Y-%m-%d}.png"
            if not p.exists():
                continue
            mo, mla, mlo, *_ = mg.lire(p, tab); q = np.isfinite(mo)
            if acc is None:
                acc, n = np.zeros(mo.shape), np.zeros(mo.shape)
            acc[q] += mo[q]; n[q] += 1
    M = np.where(n >= 4, acc / np.maximum(n, 1), np.nan)
    g = RegularGridInterpolator((mla[::-1], mlo), M[::-1], bounds_error=False, method="nearest")
    r = {"fenetre": nom, "regime": "tempête" if "pous" in nom else "propre"}
    for ax, fin in AXES.items():
        s = np.linspace(0, 1, 60)
        v = pd.Series(g(np.c_[BOD[0] + s * (fin[0] - BOD[0]), BOD[1] + s * (fin[1] - BOD[1])]))
        km = s * 111 * np.hypot(fin[0] - BOD[0], (fin[1] - BOD[1]) * np.cos(np.radians(15)))
        profils[(nom, ax)] = (km, v.rolling(5, center=True, min_periods=2).mean().values)
        r[f"aod_bodele_{ax}"] = v.iloc[:6].mean(); r[f"aod_fin_{ax}"] = v.iloc[-6:].mean()
        r[f"baisse_{ax}"] = v.iloc[:6].mean() / v.iloc[-6:].mean()
    lignes.append(r)
t = pd.DataFrame(lignes).set_index("fenetre"); t.to_csv(OUT / "gradient_observe.csv", float_format="%.3f")

# vent ISD
def lire_isd(p):
    d = pd.read_csv(p, low_memory=False)
    if d.empty:
        return d
    w = d.WND.astype(str).str.split(",", expand=True)
    d["dir"] = pd.to_numeric(w[0], errors="coerce").where(lambda x: x <= 360)
    d["vit"] = (pd.to_numeric(w[3], errors="coerce") / 10).where(lambda x: x < 90)
    d["ok"] = w[1].isin(["1", "5", "9"])
    d["t"] = pd.to_datetime(d.DATE) + pd.Timedelta(hours=1)          # heure locale
    return d[d.ok & d.vit.notna()]
v = []
for f in fen.itertuples():
    nom = f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}"
    for st in ("faya", "ndjamena"):
        d = lire_isd(RAC / f"donnees/isd/isd_{st}_{nom}.csv")
        if d.empty:
            continue
        d = d[(d.t >= f.debut) & (d.t < pd.Timestamp(f.fin) + pd.Timedelta(days=1))]
        dd = d[d.vit > 0.5]
        u, w_ = -np.sin(np.radians(dd.dir)) * dd.vit, -np.cos(np.radians(dd.dir)) * dd.vit
        dirmoy = (np.degrees(np.arctan2(-u.mean(), -w_.mean())) + 360) % 360
        matin, ap = d[d.t.dt.hour.between(8, 11)].vit.mean(), d[d.t.dt.hour.between(14, 17)].vit.mean()
        nuit = d[(d.t.dt.hour >= 22) | (d.t.dt.hour <= 4)].vit.mean()
        v.append({"fenetre": nom, "station": st, "n": len(d), "vit_moy": d.vit.mean(), "dir_vecteur_moy": dirmoy,
                  "calme_%": 100 * (d.vit <= 0.5).mean(), "vit_nuit": nuit, "vit_matin_8_11h": matin, "vit_apresmidi_14_17h": ap})
v = pd.DataFrame(v); v.to_csv(OUT / "vent_isd.csv", index=False, float_format="%.2f")
pd.set_option("display.width", 220)
print(t[[c for c in t.columns if c.startswith("baisse") or c.startswith("aod_bodele_N")] + ["regime"]].round(2).to_string())
print(v.round(1).to_string(index=False))

# figure
K, OR, BL, GR = "#222222", "#c0622b", "#3a6ea5", "#8a8a8a"
plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
def en(s):   # textes de la figure en anglais
    for a_, b_ in (("lac Tchad", "Lake Chad"), ("Niger oriental", "eastern Niger"), ("propre", "little dust"),
                   ("poussière", "storms"), ("poussiere", "storms"), ("tempête", "storms")):
        s = s.replace(a_, b_)
    return s
fig, ax = plt.subplots(1, 3, figsize=(18, 4.8), gridspec_kw={"width_ratios": [1.5, 1.3, 1.2]})
a = ax[0]; x = np.arange(len(t)); w = 0.26
for k, (axn, c) in enumerate(zip(AXES, [K, BL, GR])):
    a.bar(x + (k - 1) * w, t[f"baisse_{axn}"], w, color=c, label=f"Bodélé → {en(axn)}")
a.axhline(1, color=GR, lw=0.8, ls="--"); a.set_yscale("log")
a.set_xticks(x); a.set_xticklabels([en(n).replace("_", "\n") for n in t.index], fontsize=7)
a.set(ylabel="AOD at Bodélé / AOD at arrival (MODIS)", title="a) Observed decrease of optical depth,\nby direction (higher = stronger decrease)")
a.set_ylim(top=a.get_ylim()[1] * 1.9); a.legend(frameon=False, fontsize=8, loc="upper right", ncol=3)
a = ax[1]
for reg, ls in [("propre", "-"), ("tempête", "--")]:
    for axn, c in zip(AXES, [K, BL, GR]):
        ps = [profils[(n, axn)] for n in t.index if t.loc[n, "regime"] == reg]
        km = ps[0][0]; moy = np.nanmean([p[1] for p in ps], axis=0)
        a.plot(km, moy, ls, color=c, lw=1.6, label=f"{en(axn)}, {en(reg)}")
a.set(xlabel="distance from Bodélé (km)", ylabel="mean MODIS AOD", ylim=(0, None),
      title="b) Mean profiles along the three axes\n(solid: little dust; dashed: storms)")
a.legend(frameon=False, fontsize=7.5, ncol=2)
a = ax[2]
for st, c in [("faya", OR), ("ndjamena", K)]:
    for reg, ls in [("propre", "-"), ("tempête", "--")]:
        noms = [n for n in t.index if t.loc[n, "regime"] == reg]
        ds = [lire_isd(RAC / f"donnees/isd/isd_{st}_{n}.csv") for n in noms]
        d = pd.concat([x for x in ds if not x.empty])
        gq = d.groupby(d.t.dt.hour).vit.mean()
        a.plot(gq.index, gq.values, ls, marker="o", ms=3, color=c, label=f"{'Faya-Largeau' if st == 'faya' else 'N’Djamena'}, {en(reg)}")
a.set(xlabel="local time", ylabel="10 m wind (m/s, mean)", xticks=range(0, 24, 3),
      title="c) Diurnal cycle of observed wind (NOAA ISD)\n(morning maximum = low-level jet mixing down)")
a.legend(frameon=False, fontsize=7.5)
fig.suptitle("Observed Bodélé → N'Djamena gradient, observations only: MODIS AOD (10 windows) and NOAA ISD wind", y=1.03, fontsize=11.5)
fig.savefig(OUT / "fig_gradient_observe.png", dpi=115, bbox_inches="tight"); print(OUT / "fig_gradient_observe.png")
