"""Diagnostic (c) : l'argile qui pilote β dans AFWA est-elle juste ?
β = 10^(13,6·argile − 6), plafonné à 5,25e-4 (argile ≥ 0,20) — lu dans chem/module_gocart_dust_afwa.F (WRF 4.7.1) ;
l'émission est proportionnelle à β. Argile de WRF : CLAYFRAC (jeu WPS clayfrac_5m) ; argile indépendante : SoilGrids 2.0
(ISRIC, 0–5 cm, moyenne, g/kg), agrégée sur les mailles du d01. Aucune nouvelle simulation.
"""
import glob
from pathlib import Path
import numpy as np, netCDF4, rasterio
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]
SG = B / "donnees/soilgrids"
REG = {"Bodélé": (16, 17.8, 16.5, 19), "north of Faya": (17.8, 20, 17, 21), "Kanem": (13, 16, 14, 18),
       "Mourdi": (15.5, 20, 21, 24), "N'Djamena ±1°": (11.1, 13.1, 14, 16)}
RUNS = {"F1 2020-21 propre": B / "runs_v2/2020-21_propre/wrf", "F2 2020-21 poussière": B / "runs_v2/2020-21_poussiere/wrf",
        "F3 2021-22 propre": B / "runs_v2/2021-22_propre/wrf", "F5 2022-23 propre": B / "tests/2022-23_propre_A300_veg/wrf"}
beta = lambda c: np.minimum(10 ** (13.6 * c - 6.0), 5.25e-4)

with netCDF4.Dataset(B / "runs_v3/2020-21_poussiere/wps/geo_em.d01.nc") as d:
    la, lo = d["XLAT_M"][0], d["XLONG_M"][0]; cw = np.asarray(d["CLAYFRAC"][0]); terre = np.asarray(d["LANDMASK"][0]) > 0.5
    ero = np.asarray(d["EROD"][0]).sum(0)
lat1, lon1 = la[:, 0], lo[0, :]
with rasterio.open(SG / "clay_0-5cm.tif") as r:
    a = r.read(1).astype(float); T = r.transform
a[a <= 0] = np.nan; a /= 1000.0                     # g/kg -> fraction
ny, nx = a.shape
plat = T.f + (np.arange(ny) + 0.5) * T.e; plon = T.c + (np.arange(nx) + 0.5) * T.a
# agrégation : chaque pixel SoilGrids va à la maille WRF la plus proche
jj = np.abs(plat[:, None] - lat1[None, :]).argmin(1); ii = np.abs(plon[:, None] - lon1[None, :]).argmin(1)
J, I = np.meshgrid(jj, ii, indexing="ij"); ok = np.isfinite(a)
s = np.zeros(cw.shape); n = np.zeros(cw.shape)
np.add.at(s, (J[ok], I[ok]), a[ok]); np.add.at(n, (J[ok], I[ok]), 1)
cs = np.where(n > 20, s / np.maximum(n, 1), np.nan)
cs[(la < 12.2) | (la > 20.8) | (lo < 13.2) | (lo > 24.8)] = np.nan

E = {}
for nom, run in RUNS.items():
    fs = sorted(glob.glob(str(run / "wrfout_d01_*")))
    with netCDF4.Dataset(fs[3]) as d0, netCDF4.Dataset(fs[-1]) as d1:
        E[nom] = np.asarray(d1["TOT_EDUST"][-1], float) - np.asarray(d0["TOT_EDUST"][0], float)

L = ["Argile 0–5 cm : WRF (clayfrac_5m) face à SoilGrids 2.0, mailles du d01 ; β d'AFWA calculé avec chacune",
     f"{'région':15s} {'argile WRF':>10s} {'SoilGrids':>10s} {'β WRF':>9s} {'β SoilGr.':>9s} {'β WRF/β SG':>10s}  part de l'émission WRF (F1 F2 F3 F5)"]
res = {}
for z, (p, q, r_, t) in REG.items():
    m = terre & (la >= p) & (la <= q) & (lo >= r_) & (lo <= t) & np.isfinite(cs)
    w, g = np.median(cw[m]), np.median(cs[m]); bw, bg = beta(cw[m]).mean(), beta(cs[m]).mean()
    parts = " ".join(f"{100 * e[m].sum() / e[terre].sum():5.1f}%" for e in E.values())
    res[z] = (w, g, bw, bg)
    L.append(f"{z:15s} {w:10.2f} {g:10.2f} {bw:9.1e} {bg:9.1e} {bw / bg:10.1f}  {parts}")
zb, zd = res["Bodélé"], res["north of Faya"]
L.append(f"\nRapport β nord de Faya / Bodélé : avec l'argile WRF ×{zd[2] / zb[2]:.0f} ; avec SoilGrids ×{zd[3] / zb[3]:.1f}")
m = terre & np.isfinite(cs)
L.append(f"Mailles de la zone où β WRF est au plafond (argile ≥ 0,20) : {100 * (cw[m] >= 0.2).mean():.0f} % ; avec SoilGrids : {100 * (cs[m] >= 0.2).mean():.0f} %")
for nom, e in E.items():
    L.append(f"{nom} : part de l'émission totale du domaine émise là où β WRF est au plafond : {100 * e[terre & (cw >= 0.2)].sum() / e[terre].sum():.0f} %")
aire = lambda z: float((np.cos(np.radians(la)) * (terre & (la >= REG[z][0]) & (la <= REG[z][1]) & (lo >= REG[z][2]) & (lo <= REG[z][3]))).sum()); boite = lambda z: terre & (la >= REG[z][0]) & (la <= REG[z][1]) & (lo >= REG[z][2]) & (lo <= REG[z][3])
L.append("Émission nord de Faya / Bodélé (F1 F2 F3 F5) : totale " + " ".join(f"×{e[boite('north of Faya')].sum() / e[boite('Bodélé')].sum():.1f}" for e in E.values()) + " ; par km² " + " ".join(f"×{e[boite('north of Faya')].mean() / e[boite('Bodélé')].mean():.1f}" for e in E.values()) + f" ({int(boite('north of Faya').sum())} et {int(boite('Bodélé').sum())} mailles)")
txt = "\n".join(L); print(txt); (B / "synthese/diag_argile.txt").write_text(txt + "\n")

ext = (13, 25, 12, 21)
fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
for k, (c, tit) in enumerate(((cw, "a) WRF clay (clayfrac_5m)"), (cs, "b) SoilGrids 2.0 clay (0–5 cm), on the WRF grid"))):
    pc = ax[k].pcolormesh(lo, la, np.where(terre, c, np.nan), cmap="Oranges", vmin=0, vmax=0.4, shading="auto")
    ax[k].contour(lo, la, np.where(terre, c, np.nan), [0.2], colors="k", linewidths=1)
    ax[k].set(xlim=ext[:2], ylim=ext[2:], title=tit, xlabel="longitude", ylabel="latitude")
    for z, (p, q, r_, t) in REG.items():
        ax[k].add_patch(plt.Rectangle((r_, p), t - r_, q - p, fill=False, ec="0.25", lw=0.9, ls="--"))
        ax[k].text(r_ + 0.1, q - 0.45, z, fontsize=7.5)
fig.colorbar(pc, ax=ax[:2], shrink=0.85, label="clay fraction (black line: 0.20 = cap of β)")
x = np.linspace(0, 0.4, 200); ax[2].semilogy(x, beta(x), color="#d4531a", lw=2)
for z, mk in zip(REG, "osD^v"):
    w, g, *_ = res[z]
    ax[2].plot(w, beta(w), mk, color="#d4531a", ms=8, label=f"{z} (WRF)"); ax[2].plot(g, beta(g), mk, mfc="none", color="#2b6cb0", ms=8, label=f"{z} (SoilGrids)")
ax[2].set(title="c) AFWA β = 10^(13.6·clay − 6), capped", xlabel="clay fraction (regional median)", ylabel="β (sandblasting efficiency)")
ax[2].legend(fontsize=7, frameon=False, ncol=2); ax[2].spines[["top", "right"]].set_visible(False)
fig.suptitle("Clay and AFWA dust emission: the WRF input map and SoilGrids 2.0", fontsize=11.5)
out = B / "synthese/fig_diag_argile.png"; fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
