"""Figure de situation : N'Djamena, Bodélé et les domaines du modèle ; PM2.5 mensuel de l'ambassade — 09/12/2026.
Relief : HGT de geo_em d01 (WPS) ; frontières et lacs : Natural Earth 10 m (cartopy, hors ligne) ; PM2.5 : donnees/ambassade_pm25_finale.csv (règle « tempete »,
comme fourchette_observee_v3.py ; moyenne de toutes les heures du mois, comme statistiques_pm25.py). Version 2, 22/12/2026.
  figure_situation.py  ->  synthese/fig_situation.png
"""
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
import cartopy.crs as ccrs, cartopy.feature as cf

B = Path(__file__).resolve().parents[1]
with netCDF4.Dataset(B / "runs_v3/2020-21_poussiere/wps/geo_em.d01.nc") as d:
    la, lo, z = np.asarray(d["XLAT_M"][0]), np.asarray(d["XLONG_M"][0]), np.asarray(d["HGT_M"][0])
with netCDF4.Dataset(B / "runs_v3/2020-21_poussiere/wps/geo_em.d02.nc") as d:
    la2, lo2 = np.asarray(d["XLAT_M"][0]), np.asarray(d["XLONG_M"][0])

fig = plt.figure(figsize=(15, 6.2)); gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1], wspace=0.12)
a = fig.add_subplot(gs[0], projection=ccrs.PlateCarree())
bornes = [1000, 1500, 2000, 3500]
from matplotlib.colors import ListedColormap
cm = ListedColormap(plt.get_cmap("Greys")(np.linspace(0.25, 0.8, len(bornes)))); norm = BoundaryNorm(bornes, cm.N, extend="max")
p = a.pcolormesh(lo, la, np.ma.masked_less(z, bornes[0]), cmap=cm, norm=norm, shading="auto", transform=ccrs.PlateCarree())
a.add_feature(cf.NaturalEarthFeature("cultural", "admin_0_boundary_lines_land", "10m"), edgecolor="0.35", facecolor="none", lw=0.7)
a.add_feature(cf.NaturalEarthFeature("physical", "lakes", "10m"), edgecolor="#2c5d8f", facecolor="#a9c4de", lw=0.6)
cadre = lambda X, Y, **k: a.plot([X[0, 0], X[0, -1], X[-1, -1], X[-1, 0], X[0, 0]], [Y[0, 0], Y[0, -1], Y[-1, -1], Y[-1, 0], Y[0, 0]], transform=ccrs.PlateCarree(), **k)
cadre(lo, la, color="k", ls="--", lw=1.1); cadre(lo2, la2, color="#b3352a", ls="--", lw=1.1)
a.text(lo[-1, 0] + 0.3, la[-1, 0] - 0.8, "model domain d01 (27 km)", fontsize=8)
a.text(lo2[0, 0] + 0.2, la2[0, 0] + 0.3, "d02 (9 km)", fontsize=8, color="#b3352a")
LIEUX = {"N'Djamena": (15.05, 12.13, "k*", 13), "Faya-Largeau": (19.11, 17.92, "ko", 5)}
for n, (x, y, m, s) in LIEUX.items():
    a.plot(x, y, m, ms=s, transform=ccrs.PlateCarree()); a.text(x + 0.35, y - 0.35, n, fontsize=9, weight="bold" if n == "N'Djamena" else "normal")
for n, (x, y) in {"Bodélé\nDepression": (14.6, 17.0), "Kanem": (15.6, 14.6), "Lake Chad": (13.3, 13.5),
                  "Tibesti": (18.0, 21.3), "Ennedi": (22.9, 16.5), "CHAD": (19.5, 14.2), "NIGER": (9.5, 18.0), "NIGERIA": (8.0, 10.0),
                  "CAMEROON": (13.0, 7.0), "SUDAN": (25.5, 14.0), "LIBYA": (19.5, 23.5), "C.A.R.": (20.0, 6.5)}.items():
    a.text(x, y, n, fontsize=8 if n.isupper() else 8.5, ha="center", color="0.25" if n.isupper() else "k", style="normal" if n.isupper() else "italic")
for nom, (y0, y1, x0, x1), tx, ty in (("", (16, 17.8, 16.5, 19), 0, 0), ("area north\nof Faya", (17.8, 20, 17, 21), 21.2, 19.4)):
    a.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color="k", lw=0.9, ls=":", transform=ccrs.PlateCarree()); a.text(tx, ty, nom, fontsize=8.5, style="italic", va="center") if nom else None
a.annotate("", xy=(15.4, 12.6), xytext=(17.3, 16.4), arrowprops=dict(arrowstyle="->", color="#d4531a", lw=1.5))
a.text(16.9, 14.3, "~600 km", color="#d4531a", fontsize=8.5, rotation=60)
a.set_extent([3, 29, 3, 25.5], crs=ccrs.PlateCarree())
gl = a.gridlines(draw_labels=True, lw=0.3, color="0.8"); gl.top_labels = gl.right_labels = False
cb = fig.colorbar(p, ax=a, orientation="horizontal", fraction=0.04, pad=0.07, label="terrain height (m); nothing shaded below 1000 m")
a.set_title("a) Location: N'Djamena, the Bodélé Depression and the model domains", fontsize=10.5)

s = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True)
H = pd.Timedelta(hours=1); s.index = s.index.tz_convert(None); s = s[~s.index.duplicated()]
i_ = pd.concat([pd.read_csv(f, low_memory=False, usecols=["DATE", "VIS"]) for f in sorted((B / "donnees/isd/ndjamena_complet").glob("20*.csv"))])
v = pd.Series((pd.to_numeric(i_.VIS.astype(str).str.split(",").str[0], errors="coerce") / 1000).values, index=pd.to_datetime(i_.DATE)).sort_index(); v = v[v < 999]
s = s[[(q == 0) or bool((q & 13) > 0 and (v[t - H:t + H] <= 5).any()) for t, q in zip(s.index, s.qc)]].pm25.dropna()
mm = s.groupby(s.index.month).mean(); print(mm.round(0).astype(int).to_dict(), len(s))
b = fig.add_subplot(gs[1]); mois = ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"]
sec = [1, 2, 3, 4, 11, 12]
b.bar(mm.index, mm.values, 0.7, color=["#d4531a" if m_ in sec else "#9a9a9a" for m_ in mm.index])
for x, v in zip(mm.index, mm.values): b.text(x, v + 3, f"{v:.0f}", ha="center", fontsize=8)
b.axhline(15, color="#2c5d8f", ls="--", lw=1); b.text(12.75, 15, "WHO daily\nguideline: 15", ha="left", va="center", fontsize=8, color="#2c5d8f"); b.set_xlim(0.4, 12.65)
b.axvspan(5.6, 9.4, color="#e8eef5", zorder=0); b.text(7.5, mm.max() * 0.97, "rainy season\n(June–September)", ha="center", fontsize=8.5, color="#2c5d8f")
b.set_xticks(range(1, 13), mois); b.set_ylabel("mean PM2.5 (µg/m³)")
b.set_title("b) Monthly mean PM2.5 at the US Embassy, 2020–2025\n(orange: dry season November–April)", fontsize=10.5)
b.spines[["top", "right"]].set_visible(False)
out = B / "synthese/fig_situation.png"; fig.savefig(out, dpi=110, bbox_inches="tight"); print(out)
