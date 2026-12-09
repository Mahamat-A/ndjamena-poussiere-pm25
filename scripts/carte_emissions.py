"""Carte des émissions de poussière cumulées par WRF-Chem (AFWA) sur une fenêtre, par région et par jour.
Usage : python carte_emissions.py <dossier wrf> <nom> <début AAAA-MM-JJ> <fin exclue AAAA-MM-JJ>
Source : TOT_EDUST (émission accumulée depuis le départ, kg/m², 0,2–20 µm), domaine d01 (27 km).
Ne dit PAS quelle part arrive à N'Djamena : seulement où et quand WRF émet.
"""
import sys, glob
from pathlib import Path
import numpy as np, netCDF4
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import cartopy.crs as ccrs, cartopy.feature as cf
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0, str(Path(__file__).parent)); import modis_gibs as mg

run, nom, debut, fin = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
OUT = run
Z = {"Bodélé": (16, 17.8, 16.5, 19), "Djourab": (17.8, 20, 17, 21), "Kanem": (13, 16, 14, 18),
     "Mourdi (est du Djourab)": (15.5, 20, 21, 24), "Ténéré (Niger)": (16, 20, 8, 14),
     "N'Djamena ±1°": (11.1, 13.1, 14, 16), "Niger/Nigeria": (12, 16, 8, 13), "Nord > 20 N": (20, 25, 5, 28)}
NDJ, BOD = (12.13, 15.05), (17.0, 18.0)

fs = sorted(glob.glob(str(run / "wrfout_d01_*")))
jours = [Path(f).name[11:21] for f in fs]
with netCDF4.Dataset(fs[0]) as d:
    la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0])
    m = np.asarray(d["MAPFAC_M"][0]); dx = d.DX
    terre = np.asarray(d["XLAND"][0]) < 1.5
aire = (dx / m) ** 2                                   # m² par maille
with netCDF4.Dataset(run / "wrfinput_d01") as d:
    argile = np.asarray(d["CLAYFRAC"][0]); veg = np.asarray(d["VEGFRA"][0])

def cumul(jour):                                       # émission accumulée au jour J à 00 h
    with netCDF4.Dataset(fs[jours.index(jour)]) as d:
        return np.asarray(d["TOT_EDUST"][0], dtype=float)

sel = [j for j in jours if debut <= j <= fin]
C = np.stack([cumul(j) for j in sel])                 # (n+1, y, x)
J = np.diff(C, axis=0)                                 # émission par jour, kg/m²
E = (C[-1] - C[0]) * 1e3                               # g/m² sur la fenêtre
U = np.zeros_like(la); V = np.zeros_like(la); n = 0
for f in fs:
    if debut <= Path(f).name[11:21] < fin:
        with netCDF4.Dataset(f) as d:
            U += np.asarray(d["U10"][:]).sum(0); V += np.asarray(d["V10"][:]).sum(0); n += d["U10"].shape[0]
U /= n; V /= n

# région de chaque maille (première boîte qui la contient, sinon « reste »)
reg = np.full(la.shape, "reste du domaine", dtype=object)
for z, (p, q, r, s) in reversed(list(Z.items())):
    reg[(la >= p) & (la <= q) & (lo >= r) & (lo <= s)] = z
noms = list(Z) + ["reste du domaine"]
tot = {z: float((E[reg == z] * aire[reg == z]).sum() / 1e12) for z in noms}          # Mt (1e12 g)
jour_reg = {z: (J[:, reg == z] * aire[reg == z]).sum(1) / 1e9 for z in noms}         # Mt/jour (kg -> Mt : 1e9)
T = sum(tot.values())

lignes = [f"Fenêtre {nom} : émission de poussière WRF du {debut} au {fin} (exclu), domaine d01",
          f"total domaine {T:.1f} Mt ; maximum {E.max():.0f} g/m² à {la.flat[E.argmax()]:.1f} N {lo.flat[E.argmax()]:.1f} E"]
for z in noms:
    msk = reg == z
    lignes.append(f"{z:18s} {tot[z]:7.2f} Mt  {100*tot[z]/T:5.1f} %   moyenne {E[msk].mean():6.1f} g/m²   "
                  f"argile médiane {np.median(argile[msk & terre]):.2f}   mailles émettrices {(E[msk] > 1).sum()}")
lignes.append("jour       " + " ".join(f"{z[:9]:>10s}" for z in noms))
for i, j in enumerate(sel[:-1]):
    lignes.append(f"{j} " + " ".join(f"{jour_reg[z][i]:10.3f}" for z in noms))
texte = "\n".join(lignes); print(texte)
(OUT / "emissions_regions.txt").write_text(texte + "\n")

# ---------- figure ----------
def rond(x):
    e = 10 ** np.floor(np.log10(x)); return round(x / e) * e
def classes(vmax):                                     # 5 classes rondes, la 1re ≈ ¼ du max, la dernière ouverte jusqu'au max
    b = rond(vmax / 4); pas = rond((vmax - b) / 5)
    return [b + k * pas for k in range(5)] + [vmax * 1.001]

# épaisseur optique moyenne par région, WRF (poussière) et MODIS (total), mêmes passages et pixels
with netCDF4.Dataset(run / "aod_poussiere_d01.nc") as d:
    TT = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = d["aod_poussiere_550"][:]
    alat, alon = d["lat"][:], d["lon"][:]
tab, accm, accw, nn = mg.table(), None, None, None
for j in pd.date_range(debut, fin, freq="D", inclusive="left"):
    for sat, h in [("Terra", 9), ("Aqua", 12)]:
        p = mg.DOS / f"{sat}_DB_{j:%Y-%m-%d}.png"; ts = pd.Timestamp(f"{j:%Y-%m-%d} {h:02d}:00")
        if not p.exists() or ts not in TT:
            continue
        mo, mla, mlo, *_ = mg.lire(p, tab)
        g = RegularGridInterpolator((alat[:, 0], alon[0, :]), A[TT.get_loc(ts)], bounds_error=False)
        LA, LO = np.meshgrid(mla, mlo, indexing="ij"); w = g((LA, LO)); q = np.isfinite(mo) & np.isfinite(w)
        if accm is None:
            accm, accw, nn = np.zeros(mo.shape), np.zeros(mo.shape), np.zeros(mo.shape)
        accm[q] += mo[q]; accw[q] += w[q]; nn[q] += 1
M_, W_ = np.where(nn >= 3, accm / np.maximum(nn, 1), np.nan), np.where(nn >= 3, accw / np.maximum(nn, 1), np.nan)
LAg, LOg = np.meshgrid(mla, mlo, indexing="ij"); okm = np.isfinite(M_) & np.isfinite(W_)
aod = {}
for z, (p, q, r, s_) in Z.items():
    k_ = okm & (LAg >= p) & (LAg <= q) & (LOg >= r) & (LOg <= s_)
    aod[z] = (float(M_[k_].mean()), float(W_[k_].mean()), int(k_.sum())) if k_.sum() else (np.nan, np.nan, 0)
lignes2 = ["épaisseur optique moyenne aux mêmes passages : région  MODIS(total)  WRF(poussière)  WRF/MODIS  pixels"]
for z, (m_, w_, k_) in aod.items():
    lignes2.append(f"{z:24s} {m_:6.3f} {w_:6.3f}  ×{w_/m_:5.2f}  {k_}")
print("\n".join(lignes2))
with open(OUT / "emissions_regions.txt", "a") as fo:
    fo.write("\n".join(lignes2) + "\n")
orange = ListedColormap(["#fde0c5", "#fbb27a", "#f2803f", "#d4531a", "#9c3305"])
proj = ccrs.PlateCarree()
fig = plt.figure(figsize=(24, 12))

def fond(a, titre):
    a.set_extent([lo.min(), lo.max(), la.min(), la.max()], proj)
    a.add_feature(cf.BORDERS, lw=0.5, edgecolor="0.45"); a.add_feature(cf.COASTLINE, lw=0.5, edgecolor="0.45")
    a.add_feature(cf.LAKES, facecolor="none", edgecolor="0.45", lw=0.5)
    for z, (p, q, r, s) in Z.items():
        if z == "Nord > 20 N": continue
        a.plot([r, s, s, r, r], [p, p, q, q, p], "k-", lw=0.9, transform=proj)
        a.text(r + 0.1, q - 0.15, z, fontsize=8, va="top", transform=proj)
    a.plot(NDJ[1], NDJ[0], "k*", ms=11, transform=proj)
    a.gridlines(draw_labels=["left", "bottom"], lw=0.3, color="0.8")
    a.set_title(titre, fontsize=10.5)

a = fig.add_subplot(2, 3, 1, projection=proj)
b = classes(E.max()); Em = np.where(E >= b[0], E, np.nan)
cs = a.pcolormesh(lo, la, Em, cmap=orange, norm=BoundaryNorm(b, 5), transform=proj)
a.contour(lo, la, E, levels=[10], colors="#9c3305", linewidths=0.8, linestyles="--", transform=proj)
k = 6; a.quiver(lo[::k, ::k], la[::k, ::k], U[::k, ::k], V[::k, ::k], scale=90, width=0.0022, color="0.25", transform=proj)
fond(a, f"a) Émission cumulée {debut} → {fin} (g/m²) ; flèches : vent moyen à 10 m\nrien sous {b[0]:g} g/m² (≈ ¼ du max) ; tirets : 10 g/m² (émission faible mais étendue)")
fig.colorbar(cs, ax=a, shrink=0.75, label="g/m²")

a = fig.add_subplot(2, 3, 2, projection=proj)
ca = np.where(terre, argile * 100, np.nan)
cs = a.pcolormesh(lo, la, ca, cmap="Greys", vmin=0, vmax=40, transform=proj)
fond(a, "b) Argile de WRF (%) — l'émission AFWA croît en 10^(13,6 × argile)")
fig.colorbar(cs, ax=a, shrink=0.75, label="%")

a = fig.add_subplot(2, 3, 4)
ordre = sorted(noms, key=lambda z: -tot[z])
y = np.arange(len(ordre))
a.barh(y, [tot[z] for z in ordre], color="#d4531a", height=0.6)
for i, z in enumerate(ordre):
    a.text(tot[z], i, f"  {tot[z]:.2f} Mt ({100*tot[z]/T:.0f} %)", va="center", fontsize=9)
a.set_yticks(y, ordre); a.invert_yaxis(); a.set_xlim(0, max(tot.values()) * 1.35)
a.set_xlabel("masse émise sur la fenêtre (Mt)"); a.spines[["top", "right"]].set_visible(False)
a.set_title(f"c) Masse émise par région (total {T:.1f} Mt)", fontsize=10.5)

a = fig.add_subplot(2, 3, 5)
x = np.arange(len(sel) - 1)
coul = {"Bodélé": "#9c3305", "Djourab": "#f2803f", "Kanem": "#2b6cb0", "N'Djamena ±1°": "#000000",
        "Niger/Nigeria": "#7b9e3a", "Mourdi (est du Djourab)": "#f6c28b", "Ténéré (Niger)": "#6b4c9a", "Nord > 20 N": "#a0a0a0", "reste du domaine": "#d0d0d0"}
bas = np.zeros(len(x))
for z in ordre:
    a.bar(x, jour_reg[z], bottom=bas, color=coul[z], label=z, width=0.75, edgecolor="white", lw=1)
    bas += jour_reg[z]
a.set_xticks(x, [j[5:] for j in sel[:-1]], rotation=45, fontsize=8)
a.set_ylabel("Mt par jour"); a.spines[["top", "right"]].set_visible(False)
a.legend(fontsize=8, frameon=False, ncol=2)
a.set_title("d) Émission journalière par région", fontsize=10.5)

a = fig.add_subplot(2, 3, 3)
zs = [z for z in Z if aod[z][2] > 0]; y = np.arange(len(zs))
a.barh(y - 0.2, [aod[z][0] for z in zs], 0.38, color="#6b4c9a", label="MODIS Deep Blue (tous aérosols)")
a.barh(y + 0.2, [aod[z][1] for z in zs], 0.38, color="#d4531a", label="WRF (poussière seule)")
for i, z in enumerate(zs):
    a.text(max(aod[z][:2]), i, f"  ×{aod[z][1]/aod[z][0]:.1f}", va="center", fontsize=9)
a.set_yticks(y, zs); a.invert_yaxis(); a.legend(fontsize=8, frameon=False, loc="lower right")
a.set_xlabel("épaisseur optique moyenne à 550 nm (mêmes passages, mêmes pixels)"); a.spines[["top", "right"]].set_visible(False)
a.set_title("e) Ce que voit MODIS au-dessus de chaque région, et ce que met WRF", fontsize=10.5)
fig.suptitle(f"Où WRF-Chem (AFWA, configuration figée) émet la poussière — fenêtre {nom}, domaine 27 km", fontsize=12)
fig.tight_layout()
fig.savefig(OUT / f"fig_emissions_{nom}.png", dpi=105, bbox_inches="tight")
print("figure :", OUT / f"fig_emissions_{nom}.png")
