"""SEVIRI « Dust RGB » (EUMETView, sans compte) avec, par-dessus, le panache de WRF-Chem AFWA (contours d'AOD poussière,
d01 27 km), 6–8 janvier 2021, 06 / 09 / 12 / 15 UTC.
Lecture du Dust RGB (EUMETSAT) : poussière = magenta / rose vif ; désert clair le jour = bleu clair à cyan ;
nuages épais élevés = rouge-brun à noir ; cirrus fins = bleu très sombre à noir ; nuages bas = violet pâle."""
import os
import numpy as np, pandas as pd, netCDF4, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt, cartopy.crs as ccrs, cartopy.feature as cf
from PIL import Image
from pathlib import Path
S = Path(os.path.expanduser("~/WRF_RUNS/ndjamena_fenetres/donnees/seviri"))
R = os.path.expanduser("~/WRF_RUNS/ndjamena_chem_test/wrf_era5_mynn9_afwa/")
with netCDF4.Dataset(R + "aod_poussiere_d01.nc") as d:
    T = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = d["aod_poussiere_550"][:]; la, lo = d["lat"][:], d["lon"][:]
ND, BOD = (12.1348, 15.0557), (16.9, 18.5)
HEURES = ["06", "09", "12", "15"]
fig = plt.figure(figsize=(19, 14.5))
for r, jour in enumerate(["06", "07", "08"]):
    for c, h in enumerate(HEURES):
        a = fig.add_subplot(3, 4, r * 4 + c + 1, projection=ccrs.PlateCarree())
        im = np.asarray(Image.open(S / f"dust_2021-01-{jour}_{h}.png").convert("RGB"))
        a.imshow(im, extent=[3, 29, 3, 25], origin="upper", transform=ccrs.PlateCarree())
        w = A[T.get_loc(pd.Timestamp(f"2021-01-{jour} {h}:00"))]
        cs = a.contour(lo, la, w, levels=[0.3, 1.0], colors=["#ffe14d", "#ff2a00"], linewidths=[1.2, 1.8], transform=ccrs.PlateCarree())
        a.add_feature(cf.BORDERS, lw=0.5, edgecolor="white"); a.add_feature(cf.LAKES, facecolor="none", edgecolor="white", lw=0.6)
        a.set_extent([3.8, 28.2, 3.6, 24.9], crs=ccrs.PlateCarree())
        for (y, x), s, nom in [(ND, "wo", "N'Djamena"), (BOD, "w^", "Bodélé")]:
            a.plot(x, y, s, ms=4, mec="k", transform=ccrs.PlateCarree())
            a.text(x + 0.4, y + 0.3, nom, color="white", fontsize=7.5, transform=ccrs.PlateCarree())
        a.set_title(f"{jour} janv. 2021, {h} h UTC", fontsize=10)
fig.legend(handles=[plt.Line2D([], [], color="#ffe14d", lw=1.2, label="WRF-Chem AFWA : AOD poussière 0,3"),
                    plt.Line2D([], [], color="#ff2a00", lw=1.8, label="WRF-Chem AFWA : AOD poussière 1,0")],
           loc="lower center", ncol=2, frameon=False, fontsize=10)
fig.suptitle("SEVIRI Dust RGB (Meteosat, EUMETSAT) et panache de poussière de WRF-Chem AFWA (27 km, ERA5, MYNN)\n"
             "Poussière = magenta/rose ; désert de jour = bleu clair ; nuages épais = rouge-brun/noir ; cirrus fins = bleu sombre/noir",
             fontsize=12)
fig.tight_layout(rect=[0, 0.03, 1, 0.95], h_pad=2.2)
fig.savefig(os.path.expanduser("~/WRF_RUNS/ndjamena_chem_test/fig_seviri_test.png"), dpi=100)
print("ok")
