"""Ce que sort WRF-Chem pour une fenêtre : cartes et coupes tirées directement des wrfout.
a) poussière soulevée sur la fenêtre (sources) ; b) PM2.5 de poussière au sol + vent, d01 ; c) épaisseur optique, d01 ;
d) zoom d02 autour de N'Djamena ; e) coupe verticale Bodélé → N'Djamena ; f) poussière au-dessus de N'Djamena sur toute la fenêtre.

  figure_sorties_modele.py DOSSIER_WRF AAAA-MM-JJTHH [DEBUT FIN]
"""
import sys, glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import cartopy.crs as ccrs, cartopy.feature as cf
from scipy.spatial import cKDTree

RUN = Path(sys.argv[1]).resolve(); T0 = pd.Timestamp(sys.argv[2])
DEB = pd.Timestamp(sys.argv[3]) if len(sys.argv) > 3 else None
FIN = pd.Timestamp(sys.argv[4]) if len(sys.argv) > 4 else None
NDJ = (12.13, 15.03); BODELE = (16.8, 17.8); FAYA = (17.92, 19.11); G = 9.81
PC = ccrs.PlateCarree()


def fichier(dom, t):
    return RUN / f"wrfout_{dom}_{t:%Y-%m-%d}_00:00:00"


def lire(dom, t, var):
    with netCDF4.Dataset(fichier(dom, t)) as d:
        T = pd.to_datetime(["".join(x.astype(str)) for x in d["Times"][:]], format="%Y-%m-%d_%H:%M:%S")
        k = T.get_loc(t)
        return d[var][k]


def pm25(dom, t):
    """PM2.5 de poussière au sol, comme extraire_serie.py : (DUST_1 + 0,286·DUST_2) × ρ (PM2_5_DRY est vide avec chem_opt=401)."""
    P = lire(dom, t, "P")[0] + lire(dom, t, "PB")[0]
    T = (lire(dom, t, "T")[0] + 300) * (P / 1e5) ** 0.2857
    rho = P / (287.0 * T * (1 + 0.61 * lire(dom, t, "QVAPOR")[0]))
    return (lire(dom, t, "DUST_1")[0] + 0.286 * lire(dom, t, "DUST_2")[0]) * rho


def grille(dom):
    f = sorted(glob.glob(str(RUN / f"wrfout_{dom}_*")))[0]
    with netCDF4.Dataset(f) as d:
        return d["XLAT"][0], d["XLONG"][0]


def haut(z):
    """Max « utile » : 99e centile des valeurs non nulles (un pic isolé ne doit pas écraser toute la carte)."""
    z = np.asarray(np.ma.filled(z, np.nan), float); z = z[np.isfinite(z) & (z > 0)]
    return float(np.percentile(z, 99))


def classes(vmax, n=4):
    """Règle des cartes : classes de ≈ ¼ du max, rien sous la 1re classe."""
    vmax = float(vmax)
    if not np.isfinite(vmax) or vmax <= 0:
        raise ValueError(f"max non valable : {vmax}")
    e = 10 ** np.floor(np.log10(vmax / n)); pas = np.ceil(vmax / n / e) * e
    return np.arange(pas, pas * (n + 1) + pas / 2, pas)


def fond(a, ext):
    a.add_feature(cf.BORDERS, lw=0.6, edgecolor="#555"); a.add_feature(cf.LAKES, facecolor="none", edgecolor="#4a7fb0", lw=0.7)
    a.add_feature(cf.COASTLINE, lw=0.5)
    a.set_extent(ext, crs=PC)
    g = a.gridlines(draw_labels=True, lw=0.3, color="#aaa"); g.top_labels = g.right_labels = False
    for (la, lo), nom in [(NDJ, "N'Djamena"), (BODELE, "Bodélé"), (FAYA, "Faya")]:
        if not (ext[0] < lo < ext[1] - 0.8 and ext[2] < la < ext[3] - 0.5):
            continue
        a.plot(lo, la, "o", ms=5, color="#222", transform=PC)
        a.text(lo + 0.25, la + 0.2, nom, fontsize=8.5, weight="bold", transform=PC)


def carte(a, la, lo, z, cmap, titre, unite, u=None, v=None, pas_vent=6):
    niv = classes(haut(z))
    m = a.contourf(lo, la, z, levels=niv, cmap=cmap, extend="max", transform=PC)
    if u is not None:
        k = pas_vent
        a.quiver(lo[::k, ::k], la[::k, ::k], u[::k, ::k], v[::k, ::k], transform=PC, scale=180, width=0.0025, color="#333")
    a.set_title(titre, fontsize=10)
    plt.colorbar(m, ax=a, label=unite, shrink=0.82, pad=0.02)


la1, lo1 = grille("d01"); la2, lo2 = grille("d02")
EXT1 = [float(lo1.min()), float(lo1.max()), float(la1.min()), float(la1.max())]
EXT2 = [float(lo2.min()), float(lo2.max()), float(la2.min()), float(la2.max())]
plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(17, 16))
gs = fig.add_gridspec(3, 2, hspace=0.25, wspace=0.12)

# a) sources : poussière soulevée entre DEB et FIN (TOT_EDUST est cumulé depuis le départ)
fs = sorted(glob.glob(str(RUN / "wrfout_d01_*")))
def edust(t):
    return lire("d01", t, "TOT_EDUST")
t_deb = DEB or pd.Timestamp(Path(fs[0]).name[11:21]); t_fin = FIN or pd.Timestamp(Path(fs[-1]).name[11:21])
E = (edust(t_fin) - edust(t_deb)) * 1000                         # g m⁻²
with netCDF4.Dataset(fs[0]) as d:
    dx = d.DX
tot = float((E / 1000 * dx * dx).sum()) / 1e9                    # Mt
dist = np.hypot((la1 - NDJ[0]) * 111, (lo1 - NDJ[1]) * 111 * np.cos(np.radians(12)))
pres = float((E / 1000 * dx * dx)[dist < 300].sum()) / 1e9
a = fig.add_subplot(gs[0, 0], projection=PC); fond(a, EXT1)
carte(a, la1, lo1, E, "Oranges", f"a) Où la poussière est soulevée : émission cumulée {t_deb:%d/%m}–{t_fin:%d/%m} (d01)\n"
      f"total {tot:.0f} Mt ; dont {100 * pres / tot:.0f} % à moins de 300 km de N'Djamena", "g/m²")

# b) PM2.5 de poussière au sol + vent 10 m, d01
pm = pm25("d01", T0); u, v = lire("d01", T0, "U10"), lire("d01", T0, "V10")
a = fig.add_subplot(gs[0, 1], projection=PC); fond(a, EXT1)
carte(a, la1, lo1, pm, "Oranges", f"b) PM2.5 de poussière au sol et vent à 10 m, {T0:%d/%m/%Y %H} UTC (d01, 27 km)", "µg/m³", u, v)
a.plot([EXT2[0], EXT2[1], EXT2[1], EXT2[0], EXT2[0]], [EXT2[2], EXT2[2], EXT2[3], EXT2[3], EXT2[2]], color="#1f5fa8", lw=1.2, transform=PC)
a.text(EXT2[0] + 0.2, EXT2[2] + 0.3, "domaine d02 (9 km)", color="#1f5fa8", fontsize=8.5, transform=PC)

# c) épaisseur optique (toutes poussières, colonne entière), d01
with netCDF4.Dataset(RUN / "aod_poussiere_d01.nc") as d:                  # AOD calculée par aod_poussiere.py (Mie), AOD2D_OUT est vide
    Ta = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01")
    aod = d["aod_poussiere_550"][Ta.get_loc(T0)]; la_a, lo_a = d["lat"][:], d["lon"][:]
a = fig.add_subplot(gs[1, 0], projection=PC); fond(a, EXT1)
carte(a, la_a, lo_a, aod, "Purples", f"c) Épaisseur optique de la poussière (550 nm), {T0:%d/%m %H} UTC (d01)\nce que voit un satellite comme MODIS", "AOD")

# d) zoom d02
pm2 = pm25("d02", T0); u2, v2 = lire("d02", T0, "U10"), lire("d02", T0, "V10")
a = fig.add_subplot(gs[1, 1], projection=PC); fond(a, EXT2)
carte(a, la2, lo2, pm2, "Oranges", f"d) Zoom d02 (9 km) : PM2.5 de poussière au sol et vent, {T0:%d/%m %H} UTC", "µg/m³", u2, v2, pas_vent=5)

# e) coupe verticale Bodélé → N'Djamena (prolongée de 150 km au sud-ouest), d01
n = 120; A = np.array(BODELE); B = np.array(NDJ); B2 = B + (B - A) / np.linalg.norm(B - A) * 1.35
pts = np.linspace(A, B2, n); arbre = cKDTree(np.c_[la1.ravel(), lo1.ravel()])
_, idx = arbre.query(pts); j, i = np.unravel_index(idx, la1.shape)
dus = lire("d01", T0, "TOT_DUST")[:, j, i]
z = ((lire("d01", T0, "PH") + lire("d01", T0, "PHB")) / G)[:, j, i]; z = 0.5 * (z[1:] + z[:-1]) / 1000
hgt = lire("d01", T0, "HGT")[j, i] / 1000; pbl = lire("d01", T0, "PBLH")[j, i] / 1000
km = np.r_[0, np.cumsum(np.hypot(np.diff(pts[:, 0]) * 111, np.diff(pts[:, 1]) * 111 * np.cos(np.radians(14))))]
X = np.broadcast_to(km, z.shape)
a = fig.add_subplot(gs[2, 0])
niv = classes(haut(dus))
m = a.contourf(X, z, dus, levels=niv, cmap="Oranges", extend="max")
a.fill_between(km, 0, hgt, color="#8a6d3b"); a.plot(km, hgt + pbl, color="#1f5fa8", lw=1.5, ls="--", label="sommet de la couche de mélange (PBLH)")
k_ndj = int(np.argmin(np.hypot(pts[:, 0] - NDJ[0], pts[:, 1] - NDJ[1])))
for kk, nom in [(0, "Bodélé"), (k_ndj, "N'Djamena")]:
    a.axvline(km[kk], color="#222", lw=0.8, ls=":"); a.text(km[kk] + 8, 2.8, nom, fontsize=9, weight="bold")
a.set(ylim=[0, 3], xlim=[0, km[-1]], xlabel="distance depuis la Bodélé (km), vers le sud-ouest", ylabel="altitude (km)",
      title=f"e) Coupe verticale Bodélé → N'Djamena, {T0:%d/%m %H} UTC : poussière totale (0,2–20 µm)")
a.legend(frameon=False, fontsize=8.5, loc="upper center"); plt.colorbar(m, ax=a, label="µg/m³", pad=0.02)

# f) temps–altitude au-dessus de N'Djamena, d02 horaire
fs2 = sorted(glob.glob(str(RUN / "wrfout_d02_*")))
jj, ii = np.unravel_index(((la2 - NDJ[0]) ** 2 + (lo2 - NDJ[1]) ** 2).argmin(), la2.shape)
T, C, Z, P = [], [], [], []
for f in fs2:
    with netCDF4.Dataset(f) as d:
        T += list(pd.to_datetime(["".join(x.astype(str)) for x in d["Times"][:]], format="%Y-%m-%d_%H:%M:%S"))
        C.append(d["TOT_DUST"][:, :, jj, ii]); P.append(d["PBLH"][:, jj, ii])
        zz = (d["PH"][:, :, jj, ii] + d["PHB"][:, :, jj, ii]) / G; Z.append(0.5 * (zz[:, 1:] + zz[:, :-1]) - d["HGT"][:, jj, ii][:, None])
T = pd.DatetimeIndex(T); C = np.concatenate(C); Z = np.concatenate(Z).mean(0) / 1000; P = np.concatenate(P) / 1000
q = (T >= t_deb) & (T <= t_fin + pd.Timedelta(hours=23))
a = fig.add_subplot(gs[2, 1])
niv = classes(haut(C[q][:, Z < 3]))
m = a.contourf(T[q], Z, C[q].T, levels=niv, cmap="Oranges", extend="max")
a.plot(T[q], P[q], color="#1f5fa8", lw=1, label="sommet de la couche de mélange (PBLH)")
a.axvline(T0, color="#222", lw=0.8, ls=":")
a.set(ylim=[0, 3.3], ylabel="hauteur au-dessus du sol (km)", title="f) Poussière au-dessus de N'Djamena, toute la fenêtre (d02, chaque heure)")
a.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%d/%m")); a.legend(frameon=False, fontsize=8.5, loc="upper right")
plt.colorbar(m, ax=a, label="µg/m³", pad=0.02)

fig.suptitle(f"Sorties brutes de WRF-Chem, fenêtre {RUN.parent.name} — poussière AFWA, 27/9 km (non corrigées de la surestimation)", fontsize=13, y=0.93)
out = RUN / f"fig_sorties_modele_{RUN.parent.name}.png"
fig.savefig(out, dpi=110, bbox_inches="tight"); print(out)
print(f"émis {tot:.1f} Mt, dont {pres:.2f} Mt à < 300 km de N'Djamena ; PM2.5 max d01 {pm.max():.0f}, d02 {pm2.max():.0f} ; AOD max {aod.max():.2f}")
