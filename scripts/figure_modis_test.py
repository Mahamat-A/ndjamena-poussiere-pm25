"""MODIS Deep Blue (GIBS) face à l'AOD poussière WRF-Chem AFWA (d01 27 km, Mie), 6–8 janvier 2021.
Terra (~09:30 UTC) face à WRF 09 UTC ; Aqua (~12:30 UTC) face à WRF 12 UTC. Mêmes classes pour toutes les cartes
(comparaison modèle–satellite). Gris : pas de donnée MODIS (nuage, reflet, trou entre orbites)."""
import os
import numpy as np, pandas as pd, netCDF4, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt, cartopy.crs as ccrs, cartopy.feature as cf
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy.interpolate import RegularGridInterpolator
import modis_gibs as mg
R = os.path.expanduser("~/WRF_RUNS/ndjamena_chem_test/wrf_era5_mynn9_afwa/")
with netCDF4.Dataset(R + "aod_poussiere_d01.nc") as d:
    T = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = d["aod_poussiere_550"][:]; la, lo = d["lat"][:], d["lon"][:]
NIV = [0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 5.0]
cmap = ListedColormap(plt.get_cmap("Oranges")(np.linspace(0.2, 0.95, len(NIV) - 1))); norm = BoundaryNorm(NIV, cmap.N)
ND, BOD = (12.1348, 15.0557), (16.9, 18.5)
fig = plt.figure(figsize=(17, 12)); stats = []
for r, jour in enumerate(["2021-01-06", "2021-01-07", "2021-01-08"]):
    for c, (sat, h) in enumerate([("Terra", 9), ("Aqua", 12)]):
        m, mla, mlo, *_ = mg.lire(mg.DOS / f"{sat}_DB_{jour}.png")
        k = T.get_loc(pd.Timestamp(f"{jour} {h:02d}:00")); w = A[k]
        # WRF (grille Mercator, lat/lon quasi réguliers) ramené sur les pixels MODIS
        f = RegularGridInterpolator((la[:, 0], lo[0, :]), w, bounds_error=False, fill_value=np.nan)
        LA, LO = np.meshgrid(mla, mlo, indexing="ij"); wm = f((LA, LO))
        ok = np.isfinite(m) & np.isfinite(wm)
        stats.append((jour, sat, ok.sum(), np.median(m[ok]), np.median(wm[ok]), np.corrcoef(m[ok], wm[ok])[0, 1]))
        for cc, (champ, X, Y, titre) in enumerate([(m, mlo, mla, f"MODIS {sat} Deep Blue"), (w, lo, la, f"WRF-Chem AFWA {h:02d} UTC")]):
            a = fig.add_subplot(3, 4, r * 4 + c * 2 + cc + 1, projection=ccrs.PlateCarree())
            if cc == 0:
                a.pcolormesh(X, Y, np.where(np.isnan(champ), 1, np.nan), cmap=ListedColormap(["#d9d9d9"]), transform=ccrs.PlateCarree())
            cs = a.pcolormesh(X, Y, np.ma.masked_less(np.ma.masked_invalid(champ), NIV[0]), cmap=cmap, norm=norm, transform=ccrs.PlateCarree())
            a.add_feature(cf.BORDERS, lw=0.4, edgecolor="#555"); a.add_feature(cf.LAKES, facecolor="none", edgecolor="#6a9bc3", lw=0.4)
            a.set_extent([3.8, 28.2, 3.6, 24.9], crs=ccrs.PlateCarree())
            for (y, x), s in [(ND, "ko"), (BOD, "k^")]:
                a.plot(x, y, s, ms=3.5, transform=ccrs.PlateCarree())
            a.set_title(f"{jour[8:10]} janv. — {titre}", fontsize=9.5)
cb = fig.colorbar(cs, ax=fig.axes, orientation="horizontal", fraction=0.03, pad=0.03, ticks=NIV[:-1])
cb.set_label("AOD à 550 nm (blanc : < 0,1 ; gris : pas de donnée MODIS)")
fig.suptitle("Épaisseur optique : MODIS Deep Blue face à la poussière WRF-Chem AFWA (27 km, ERA5, MYNN) — mêmes classes partout", fontsize=12)
fig.savefig(os.path.expanduser("~/WRF_RUNS/ndjamena_chem_test/fig_modis_test.png"), dpi=110, bbox_inches="tight")
print(pd.DataFrame(stats, columns=["jour", "sat", "pixels", "MODIS méd", "WRF méd", "r"]).round(2).to_string(index=False))
