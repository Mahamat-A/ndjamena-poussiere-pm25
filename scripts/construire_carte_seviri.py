"""Carte des sources depuis SEVIRI (règle écrite le 08/12/2026 dans PLAN_SUITE.md AVANT les résultats).
Sortie : synthese/poids_erod_seviri_d01.npy et _d02.npy (poids w par maille WRF), fig_carte_seviri.png.
Application : appliquer_erod_seviri.py (EROD × w dans wrfinput après real.exe).
"""
import glob
from pathlib import Path
import numpy as np, netCDF4
from PIL import Image
from scipy.ndimage import gaussian_filter
from scipy.interpolate import RegularGridInterpolator
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]; S = B / "donnees/seviri_carte"
H, W = 660, 780; lat = 25 - (np.arange(H) + 0.5) * 22 / H; lon = 3 + (np.arange(W) + 0.5) * 26 / W
pous = np.zeros((H, W)); clair = np.zeros((H, W)); n = 0
for f in sorted(glob.glob(str(S / "dust_*.png"))):
    try:
        a = np.asarray(Image.open(f).convert("RGB")).astype(int)
    except OSError:
        continue
    if a.shape[:2] != (H, W): continue
    R, G, Bl = a[..., 0], a[..., 1], a[..., 2]; nuage = Bl < 120
    pous += (R - G >= 70) & (R >= 160) & (Bl >= 150) & ~nuage; clair += ~nuage; n += 1
F = np.where(clair > 0.3 * n, pous / np.maximum(clair, 1), 0.0)
info = [f"{n} images lues"]
res = {}
for dom in ("d01", "d02"):
    with netCDF4.Dataset(B / f"runs_v2/2021-22_propre/wrf/wrfinput_{dom}") as d:
        la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0]); hgt = np.asarray(d["HGT"][0]); erod = np.asarray(d["EROD"][0]).sum(0)
        dlat = abs(la[1, 0] - la[0, 0])
    gh = RegularGridInterpolator((la[:, 0], lo[0, :]), hgt, bounds_error=False, fill_value=0)
    LA, LO = np.meshgrid(lat, lon, indexing="ij"); haut = gh((LA, LO)) > 800
    Fm = np.where(haut, 0.0, F)
    Fs = gaussian_filter(Fm, sigma=0.25 / (22 / H))
    # moyenne des pixels SEVIRI dans chaque maille WRF
    jj = np.abs(lat[:, None] - la[:, 0][None, :]).argmin(1); ii = np.abs(lon[:, None] - lo[0, :][None, :]).argmin(1)
    J, I = np.meshgrid(jj, ii, indexing="ij"); dedans = (LA >= la.min() - dlat) & (LA <= la.max() + dlat)
    s = np.zeros(la.shape); c = np.zeros(la.shape); np.add.at(s, (J[dedans], I[dedans]), Fs[dedans]); np.add.at(c, (J[dedans], I[dedans]), 1)
    Fc = np.where(c > 0, s / np.maximum(c, 1), 0.0)
    if dom == "d01":
        F95 = np.percentile(Fc[erod > 0], 95)
    w = np.clip(Fc / F95, 0.05, 1.0)
    np.save(B / f"synthese/poids_erod_seviri_{dom}.npy", w); res[dom] = (la, lo, Fc, w, erod)
    info.append(f"{dom} : F95 (d01) = {F95:.4f} ; poids médian sur EROD>0 {np.median(w[erod > 0]):.2f} ; mailles au plafond (w=1) {int((w >= 1).sum())} ; au plancher {int((w <= 0.05).sum())}")
la, lo, Fc, w, erod = res["d01"]
REG = {"Bodélé": (16, 17.8, 16.5, 19), "Djourab": (17.8, 20, 17, 21), "bande": (14, 16.2, 16.2, 18), "Kanem": (13, 16, 14, 18), "Mourdi": (15.5, 20, 21, 24), "Ténéré": (16, 20, 8, 14)}
for z, (p, q, a_, b_) in REG.items():
    m = (la >= p) & (la <= q) & (lo >= a_) & (lo <= b_) & (erod > 0)
    info.append(f"   {z:8s} poids médian {np.median(w[m]):.2f} ; EROD médian {np.median(erod[m]):.2f} → {np.median(erod[m] * w[m]):.2f}")
txt = "\n".join(info); print(txt); (B / "synthese/carte_seviri.txt").write_text(txt + "\n")
fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
for a, (Z, t, vm) in zip(ax, ((erod, "a) EROD de Ginoux (actuel)", 1), (w, "b) Poids SEVIRI w (0,05–1)", 1), (erod * w, "c) Nouvelle érodabilité = EROD × w", 1))):
    pc = a.pcolormesh(lo, la, np.where(Z > 0, Z, np.nan), cmap="Oranges", vmin=0, vmax=vm, shading="auto"); fig.colorbar(pc, ax=a, shrink=0.8)
    for (p, q, x0, x1) in REG.values(): a.add_patch(plt.Rectangle((x0, p), x1 - x0, q - p, fill=False, ec="k", lw=0.7, ls="--"))
    a.plot(15.05, 12.13, "k*", ms=8); a.set(xlim=(8, 26), ylim=(10, 23), title=t)
fig.suptitle(f"Carte des sources corrigée par SEVIRI ({n} images, déc.–mars 2020-25, jours des fenêtres exclus)", fontsize=11.5)
out = B / "synthese/fig_carte_seviri.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
