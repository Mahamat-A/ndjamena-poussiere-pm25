"""Ce que contient le fichier ERA5 « pression » d'une fenêtre : l'atmosphère en 3D sur 37 niveaux, toutes les 3 h.
a) profil vertical au-dessus de N'Djamena (les 37 niveaux en points) ; b) coupe nord–sud le long de 15° E ;
c) carte du vent à 925 hPa (≈ 700 m, l'harmattan) ; d) coupe temps–altitude au-dessus de N'Djamena sur toute la fenêtre.

  figure_era5_3d.py [FICHIER_PL.grib] [AAAA-MM-JJTHH]
"""
import os
import sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import cartopy.crs as ccrs, cartopy.feature as cf

F = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(os.path.expanduser("~/WRF_RUNS/ndjamena_fenetres/era5/era5_2020-21_propre_pl.grib"))
T0 = pd.Timestamp(sys.argv[2] if len(sys.argv) > 2 else "2021-01-07T12")
NDJ = (12.13, 15.03); BODELE = (16.8, 18.0); SOL_NDJ = 298.0      # altitude de N'Djamena (m)
ds = xr.open_dataset(F, engine="cfgrib", backend_kwargs={"indexpath": ""})
P = ds.isobaricInhPa.values

plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(16, 10.5))
gs = fig.add_gridspec(2, 3, width_ratios=[0.9, 1.25, 1.25], hspace=0.32, wspace=0.28)

# a) profil au-dessus de N'Djamena
p = ds.sel(time=T0).sel(latitude=NDJ[0], longitude=NDJ[1], method="nearest").load()
h = p.z.values / 9.80665 / 1000; vit = np.hypot(p.u, p.v).values; sous = h * 1000 < SOL_NDJ
a = fig.add_subplot(gs[0, 0])
a.plot(p.t - 273.15, h, color="#c0622b", lw=1.5)
a.plot((p.t - 273.15)[~sous], h[~sous], "o", color="#c0622b", ms=4, label="température (°C)")
a.plot((p.t - 273.15)[sous], h[sous], "o", mfc="white", mec="#c0622b", ms=4, label="niveau sous le sol (extrapolé)")
b2 = a.twiny(); b2.spines["top"].set_visible(True)
b2.plot(vit, h, color="#1f5fa8", lw=1.5); b2.plot(vit[~sous], h[~sous], "s", color="#1f5fa8", ms=3.5)
b2.set_xlabel("vent (m/s)", color="#1f5fa8"); b2.tick_params(axis="x", colors="#1f5fa8")
for k in [0, 5, 11, 16, 22, 29, 36]:
    if not sous[k]:
        a.annotate(f"{P[k]:g} hPa", (float(p.t[k] - 273.15), h[k]), xytext=(6, 0), textcoords="offset points", fontsize=7.5, color="#555", va="center")
a.set(ylabel="altitude (km)", xlabel="température (°C)", ylim=[0, 50],
      title=f"a) Les 37 niveaux au-dessus de N'Djamena\n{T0:%d/%m/%Y %H} UTC (resserrés près du sol)")
a.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.0, 0.62))

# b) coupe nord–sud le long de 15° E, 1000–100 hPa
c = ds.sel(time=T0).sel(longitude=15.0, method="nearest").sel(isobaricInhPa=slice(1000, 100)).load()
H = c.z / 9.80665 / 1000
a = fig.add_subplot(gs[0, 1:])
niv = np.arange(-20, 21, 4)
m = a.contourf(c.latitude, H.mean("latitude"), c.v, levels=niv, cmap="RdBu", extend="both")
cs = a.contour(c.latitude, H.mean("latitude"), c.r, levels=[20, 50, 80], colors="#333", linewidths=0.8)
a.clabel(cs, fmt="HR %d %%", fontsize=7.5)
for hh in H.mean("latitude").values:
    a.axhline(hh, color="#999", lw=0.3, alpha=0.6)
for la, nom in [(NDJ[0], "N'Djamena"), (15.5, "Kanem"), (9.0, "Moundou")]:
    a.axvline(la, color="#222", lw=0.8, ls="--"); a.text(la + 0.15, 15.3, nom, fontsize=8.5)
a.set(xlim=[0, 28], ylim=[0, 16], xlabel="latitude (° N), le long de 15° E", ylabel="altitude (km)",
      title="b) Une « tranche » verticale nord–sud le long de 15° E : vent nord–sud\n(rouge = vent venant du nord, l'harmattan ; bleu = vers le nord) ; traits gris = niveaux ERA5 ; contours = humidité relative")
fig.colorbar(m, ax=a, label="composante nord–sud du vent v (m/s)", shrink=0.9)

# c) carte à 925 hPa
s = ds.sel(time=T0, isobaricInhPa=925).load(); V = np.hypot(s.u, s.v)
a = fig.add_subplot(gs[1, :2], projection=ccrs.PlateCarree())
vmax = float(V.max()); pas = max(1, round(vmax / 4)); niv = np.arange(pas, pas * 5 + 0.1, pas)   # rien sous la 1re classe
m = a.contourf(s.longitude, s.latitude, V, levels=niv, cmap="Blues", extend="max", alpha=0.85)
k = 6; a.quiver(s.longitude[::k], s.latitude[::k], s.u[::k, ::k], s.v[::k, ::k], scale=250, width=0.0022, color="#333")
a.add_feature(cf.BORDERS, lw=0.6, edgecolor="#555"); a.add_feature(cf.COASTLINE, lw=0.6)
a.add_feature(cf.LAKES, facecolor="none", edgecolor="#4a7fb0", lw=0.6)
for (la, lo), nom in [(NDJ, "N'Djamena"), (BODELE, "Bodélé")]:
    a.plot(lo, la, "o", color="#c0622b", ms=6, transform=ccrs.PlateCarree()); a.text(lo + 0.4, la + 0.3, nom, fontsize=9, weight="bold")
a.set_extent([0, 32, 0, 28]); g = a.gridlines(draw_labels=True, lw=0.3, color="#aaa"); g.top_labels = g.right_labels = False
a.set_title(f"c) Une « tranche » horizontale : vent à 925 hPa (≈ 700 m), {T0:%d/%m %H} UTC — max {vmax:.0f} m/s", fontsize=10)
fig.colorbar(m, ax=a, label="vent (m/s)", shrink=0.85)

# d) temps–altitude au-dessus de N'Djamena (sous 5 km), toute la fenêtre
t = ds.sel(latitude=NDJ[0], longitude=NDJ[1], method="nearest").sel(isobaricInhPa=slice(1000, 500))[["z", "u", "v"]].load()
Ht = (t.z / 9.80665 / 1000).mean("time"); Vt = np.hypot(t.u, t.v)
a = fig.add_subplot(gs[1, 2])
m = a.contourf(t.time, Ht, Vt.T, levels=np.arange(2, 19, 2), cmap="Blues", extend="max")
k = 4; a.barbs(t.time.values[::k], Ht.values[::2], (t.u.T[::2, ::k] * 1.944), (t.v.T[::2, ::k] * 1.944), length=4.5, lw=0.5, color="#333")
a.axhline(SOL_NDJ / 1000, color="#8a6d3b", lw=1.2); a.axvline(T0, color="#c0622b", lw=1, ls="--")
a.set(ylim=[0, 5.5], ylabel="altitude (km)", title="d) Au-dessus de N'Djamena, 0–5 km, sur toute la fenêtre\n(barbules : direction ; trait brun : le sol)")
a.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%d/%m")); plt.setp(a.get_xticklabels(), rotation=45)
fig.colorbar(m, ax=a, label="vent (m/s)", shrink=0.9)

fig.suptitle(f"Fichier ERA5 « niveaux de pression » de la fenêtre {F.stem.split('_')[1]} : 6 variables × 37 niveaux × {ds.sizes['latitude']}×{ds.sizes['longitude']} points × {ds.sizes['time']} heures",
             fontsize=12, y=1.0)
out = F.parent / f"fig_era5_3d_{F.stem.split('_')[1]}.png"
fig.savefig(out, dpi=120, bbox_inches="tight"); print(out)
print("niveaux (hPa → km au-dessus de N'Djamena) :", [(float(P[k]), round(float(h[k]), 2)) for k in range(len(P))])
