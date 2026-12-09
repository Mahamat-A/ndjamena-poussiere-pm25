"""Diagnostic (d) : où, entre Bodélé et N'Djamena, WRF s'écarte-t-il de MODIS, et pourquoi ?
Coupe Bodélé (17 N, 18 E) → N'Djamena (12,13 N, 15,05 E), 60 points, comme le critère 3 de la batterie :
 - AOD moyenne MODIS (Deep Blue, Terra 9 h / Aqua 12 h) et WRF aux mêmes passages et pixels (≥ 3 passages) ;
 - WRF le long de la coupe (d01, moyenne de la fenêtre) : masse de la colonne par classe de taille (DUST_1..5),
   émission cumulée sur la fenêtre (TOT_EDUST), part de la colonne émise localement (mailles à moins de 100 km de la coupe).
Vitesses de chute du code (module_gocart_settling.F, Stokes) : rayons 0,73 / 1,4 / 2,4 / 4,5 / 8,0 µm.
Aucune nouvelle simulation.
"""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
from scipy.interpolate import RegularGridInterpolator
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent))
import modis_gibs as mg

B = Path(__file__).resolve().parents[1]
RUNS = {"F1 propre 2020-21": (B / "runs_v2/2020-21_propre/wrf", "2021-01-06", "2021-01-19"),
        "F2 poussière 2020-21": (B / "runs_v2/2020-21_poussiere/wrf", "2021-03-18", "2021-03-31"),
        "F3 propre 2021-22": (B / "runs_v2/2021-22_propre/wrf", "2021-12-19", "2022-01-01"),
        "F5 propre 2022-23": (B / "tests/2022-23_propre_A300_veg/wrf", "2022-12-09", "2022-12-22")}
BOD, NDJ = (17.0, 18.0), (12.13, 15.05); G = 9.81
s = np.linspace(0, 1, 60); cl, co = BOD[0] + s * (NDJ[0] - BOD[0]), BOD[1] + s * (NDJ[1] - BOD[1])
dist = s * 6371 * np.radians(np.hypot(NDJ[0] - BOD[0], (NDJ[1] - BOD[1]) * np.cos(np.radians(14.5))))
R = np.array([0.73, 1.4, 2.4, 4.5, 8.0]) * 1e-6; RHO = np.array([2500, 2650, 2650, 2650, 2650.])
vs = 2 / 9 * G * RHO * R ** 2 / 1.8e-5                                            # m/s, Stokes sans correction de glissement
res, L = {}, ["Coupe Bodélé → N'Djamena (" + f"{dist[-1]:.0f} km) — vitesses de chute du code : " + ", ".join(f"{100 * v:.3f}" for v in vs) + " cm/s"]
for nom, (run, deb, fin) in RUNS.items():
    with netCDF4.Dataset(run / "aod_poussiere_d01.nc") as d:
        T = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = d["aod_poussiere_550"][:]; alat, alon = d["lat"][:], d["lon"][:]
    tab, accm, accw, n = mg.table(), None, None, None
    for j in pd.date_range(deb, fin, freq="D"):
        for sat, h in [("Terra", 9), ("Aqua", 12)]:
            p = mg.DOS / f"{sat}_DB_{j:%Y-%m-%d}.png"; ts = pd.Timestamp(f"{j:%Y-%m-%d} {h:02d}:00")
            if not p.exists() or ts not in T:
                continue
            mo, mla, mlo, *_ = mg.lire(p, tab)
            g = RegularGridInterpolator((alat[:, 0], alon[0, :]), A[T.get_loc(ts)], bounds_error=False)
            LA, LO = np.meshgrid(mla, mlo, indexing="ij"); w = g((LA, LO)); q = np.isfinite(mo) & np.isfinite(w)
            if accm is None:
                accm, accw, n = np.zeros(mo.shape), np.zeros(mo.shape), np.zeros(mo.shape)
            accm[q] += mo[q]; accw[q] += w[q]; n[q] += 1
    M_, W_ = np.where(n >= 3, accm / np.maximum(n, 1), np.nan), np.where(n >= 3, accw / np.maximum(n, 1), np.nan)
    coupe = lambda Z: RegularGridInterpolator((mla[::-1], mlo), Z[::-1], bounds_error=False, method="nearest")(np.c_[cl, co])
    lis = lambda x: pd.Series(x).rolling(5, center=True, min_periods=2).mean().values
    cm, cw = lis(coupe(M_)), lis(coupe(W_))
    # WRF : colonne par classe et émission le long de la coupe
    fs = sorted(glob.glob(str(run / "wrfout_d01_*"))); acc = None; k = 0
    for f in fs:
        if not (deb <= Path(f).name[11:21] <= fin):
            continue
        with netCDF4.Dataset(f) as d:
            la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0])
            for t in range(d["MU"].shape[0]):
                mut = np.asarray(d["MU"][t] + d["MUB"][t]); dp = np.abs((d["C1H"][t][:, None, None] * mut + d["C2H"][t][:, None, None]) * d["DNW"][t][:, None, None])
                col = np.stack([(np.asarray(d[f"DUST_{b}"][t], float) * dp).sum(0) / G * 1e-6 for b in range(1, 6)])   # mg/m²
                acc = col if acc is None else acc + col; k += 1
    col = acc / k
    with netCDF4.Dataset(fs[3]) as d0, netCDF4.Dataset(fs[-1]) as d1:
        em = (np.asarray(d1["TOT_EDUST"][-1], float) - np.asarray(d0["TOT_EDUST"][0], float)) * 1e3     # g/m² sur la fenêtre
    gi = lambda Z: RegularGridInterpolator((la[:, 0], lo[0, :]), Z, bounds_error=False, method="linear")(np.c_[cl, co])
    cb = np.stack([gi(col[b]) for b in range(5)])
    # émission dans une bande de ±100 km autour de la coupe, cumulée de Bodélé vers N'Djamena
    pts = np.c_[cl, co]; dmin = np.min(np.hypot((la[..., None] - pts[:, 0]) * 111, (lo[..., None] - pts[:, 1]) * 111 * np.cos(np.radians(14.5))), axis=-1)
    bande = dmin < 100
    proj = np.clip(((la - BOD[0]) * (NDJ[0] - BOD[0]) + (lo - BOD[1]) * (NDJ[1] - BOD[1])) / ((NDJ[0] - BOD[0]) ** 2 + (NDJ[1] - BOD[1]) ** 2), 0, 1)
    em_b = np.array([em[bande & (np.abs(proj - x) < 1 / 30)].mean() if (bande & (np.abs(proj - x) < 1 / 30)).any() else 0 for x in s])
    res[nom] = dict(cm=cm, cw=cw, cb=cb, em=gi(em), em_b=em_b)
    i0, i1 = slice(0, 6), slice(-6, None)
    rap = lambda x: np.nanmean(x[i0]) / np.nanmean(x[i1])
    L.append(f"\n{nom} : AOD Bodélé MODIS {np.nanmean(cm[i0]):.2f} WRF {np.nanmean(cw[i0]):.2f} ; N'Djamena MODIS {np.nanmean(cm[i1]):.2f} WRF {np.nanmean(cw[i1]):.2f} ;"
             f" baisse MODIS ÷{rap(cm):.2f}, WRF ÷{rap(cw):.2f}")
    for frac, lab in ((0.25, "quart"), (0.5, "moitié"), (0.75, "3/4")):
        ii = int(frac * 59); L.append(f"   à {dist[ii]:4.0f} km ({lab}) : WRF/MODIS ×{cw[ii] / cm[ii]:.2f}")
    L.append("   baisse de la colonne WRF Bodélé → N'Djamena par classe (0,73→8 µm) : " + "  ".join(f"÷{rap(cb[b]):.2f}" for b in range(5)))
    L.append(f"   émission sur la fenêtre le long de la coupe (bande ±100 km) : Bodélé {np.mean(em_b[:6]):.1f} g/m², milieu {np.mean(em_b[20:40]):.1f}, près de N'Djamena {np.mean(em_b[-12:]):.1f}")
txt = "\n".join(L); print(txt); (B / "synthese/diag_trajet.txt").write_text(txt + "\n")

coul = {"F1 propre 2020-21": "#2b6cb0", "F2 poussière 2020-21": "#d4531a", "F3 propre 2021-22": "#6b4c9a", "F5 propre 2022-23": "#7b9e3a"}
fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
for nom, r in res.items():
    ax[0].plot(dist, r["cm"], "--", color=coul[nom], lw=1.6); ax[0].plot(dist, r["cw"], "-", color=coul[nom], lw=2, label=nom)
    ax[1].plot(dist, r["cw"] / r["cm"], color=coul[nom], lw=2, label=nom)
    ax[2].plot(dist, r["em_b"], color=coul[nom], lw=2, label=nom)
ax[0].set(yscale="log", title="a) AOD le long du trajet — trait plein WRF, tirets MODIS", ylabel="épaisseur optique 550 nm")
ax[1].axhspan(0.5, 2, color="0.92"); ax[1].axhline(1, color="0.5", lw=0.8)
ax[1].set(yscale="log", title="b) Rapport WRF / MODIS (gris : à un facteur 2)", ylabel="WRF / MODIS")
ax[2].set(title="c) Émission WRF sur la fenêtre, bande ±100 km autour du trajet", ylabel="g/m² sur 14 jours")
for a in ax:
    a.set_xlabel("distance depuis Bodélé (km) → N'Djamena"); a.spines[["top", "right"]].set_visible(False); a.legend(fontsize=8, frameon=False)
fig.suptitle("Diagnostic (d) : où WRF cesse-t-il de suivre MODIS entre Bodélé et N'Djamena ?", fontsize=11.5)
out = B / "synthese/fig_diag_trajet.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
