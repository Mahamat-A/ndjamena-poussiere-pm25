"""La résolution peut-elle expliquer une partie de l'erreur ? Deux vérifications sans calcul WRF (05/12/2026), sur le test 2
(fenêtre 5, chem_opt=300 + dépôt + dust_veg=1).
1. Vent WRF à Faya-Largeau (17,92 N ; 19,11 E : HORS du domaine 9 km, seulement d01 27 km) et à N'Djamena (d02 9 km)
   contre NOAA ISD : vitesse, direction, maximum du matin (8–11 h locale). WRF interpolé à l'heure de chaque observation (sorties
   d01 toutes les 3 h → seules les heures communes sont gardées).
2. Largeur du panache : épaisseur optique moyenne (9–22/12) le long d'une coupe NORD-SUD à 16,0 E (en aval de Bodélé, dans
   le panache qui part vers l'O-SO, zone où d01 et d02 se recouvrent), pour WRF 27 km, WRF 9 km et MODIS.
Sortie : ../synthese/fig_test_resolution.png
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4, matplotlib
from scipy.interpolate import RegularGridInterpolator
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent)); import modis_gibs as mg

RAC = Path(__file__).resolve().parent.parent; T = RAC / "tests/2022-23_propre_A300_veg/wrf"; OUT = RAC / "synthese"
DEB, FIN = "2022-12-09", "2022-12-22"
ST = {"faya": (17.917, 19.111, "d01"), "ndjamena": (12.134, 15.034, "d02")}

def vent_wrf(dom, la0, lo0):
    lignes = []
    for f in sorted(glob.glob(str(T / f"wrfout_{dom}_*"))):
        if not (DEB <= Path(f).name[11:21] <= FIN): continue
        with netCDF4.Dataset(f) as d:
            la, lo = d["XLAT"][0], d["XLONG"][0]
            j, i = np.unravel_index(((la - la0) ** 2 + (lo - lo0) ** 2).argmin(), la.shape)
            for k in range(len(d.dimensions["Time"])):
                u, v = float(d["U10"][k, j, i]), float(d["V10"][k, j, i])
                lignes.append({"t": pd.Timestamp("".join(d["Times"][k].astype(str)).replace("_", " ")),
                               "vit": np.hypot(u, v), "dir": (270 - np.degrees(np.arctan2(v, u))) % 360})
    return pd.DataFrame(lignes).set_index("t")

def vent_isd(st):
    d = pd.read_csv(RAC / f"donnees/isd/isd_{st}_2022-23_propre.csv", low_memory=False)
    w = d.WND.astype(str).str.split(",", expand=True)
    o = pd.DataFrame({"t": pd.to_datetime(d.DATE), "dir": pd.to_numeric(w[0], errors="coerce"),
                      "vit": pd.to_numeric(w[3], errors="coerce") / 10, "q": w[1]})
    o = o[o.q.isin(["1", "5", "9"]) & (o.vit < 90)]
    o.loc[o.dir > 360, "dir"] = np.nan
    return o[(o.t >= DEB) & (o.t < pd.Timestamp(FIN) + pd.Timedelta(days=1))].drop_duplicates("t").set_index("t")

res = {}
for st, (la0, lo0, dom) in ST.items():
    w, o = vent_wrf(dom, la0, lo0), vent_isd(st)
    c = o.join(w, how="inner", rsuffix="_wrf")
    loc = c.index.hour + 1
    ecart = ((c.dir_wrf - c.dir + 180) % 360 - 180)
    res[st] = c
    print(f"{st} ({dom}) : {len(c)} heures communes | vitesse obs {c.vit.mean():.1f} WRF {c.vit_wrf.mean():.1f} (biais {c.vit_wrf.mean()-c.vit.mean():+.1f} m/s, r {c.vit.corr(c.vit_wrf):.2f})"
          f" | matin 8–11 h obs {c.vit[(loc>=8)&(loc<=11)].mean():.1f} WRF {c.vit_wrf[(loc>=8)&(loc<=11)].mean():.1f}"
          f" | direction : écart moyen {ecart.mean():+.0f}°, absolu {ecart.abs().mean():.0f}°")

# largeur du panache le long de 16,0 E
lats = np.linspace(10.5, 17.7, 145); LON = 16.0
prof = {}
for dom in ("d01", "d02"):
    with netCDF4.Dataset(T / f"aod_poussiere_{dom}.nc") as d:
        tt = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = np.asarray(d["aod_poussiere_550"][:]); la, lo = d["lat"][:], d["lon"][:]
    sel = (tt >= DEB) & (tt < pd.Timestamp(FIN) + pd.Timedelta(days=1)) & tt.hour.isin([9, 12])
    M = A[sel].mean(0)
    prof[f"WRF {'27' if dom == 'd01' else '9'} km"] = RegularGridInterpolator((la[:, 0], lo[0, :]), M, bounds_error=False)(np.c_[lats, np.full_like(lats, LON)])
tab, acc, n = mg.table(), None, None
for j in pd.date_range(DEB, FIN):
    for sat in ("Terra", "Aqua"):
        mo, mla, mlo, *_ = mg.lire(mg.DOS / f"{sat}_DB_{j:%Y-%m-%d}.png", tab); q = np.isfinite(mo)
        if acc is None: acc, n = np.zeros(mo.shape), np.zeros(mo.shape)
        acc[q] += mo[q]; n[q] += 1
MM = np.where(n >= 4, acc / np.maximum(n, 1), np.nan)
prof["MODIS"] = pd.Series(RegularGridInterpolator((mla[::-1], mlo), MM[::-1], bounds_error=False, method="nearest")(np.c_[lats, np.full_like(lats, LON)])).rolling(5, center=True, min_periods=2).mean().values

def largeur(p):
    p = np.asarray(p); fond = np.nanpercentile(p, 10); pic = np.nanmax(p); k = np.nanargmax(p)
    demi = fond + (pic - fond) / 2; au = np.where(p >= demi)[0]
    return lats[k], (lats[au.max()] - lats[au.min()]) * 111, pic, fond
for nom, p in prof.items():
    lk, lg, pic, fond = largeur(p)
    print(f"{nom:9s} : maximum {pic:.2f} à {lk:.1f} N, fond {fond:.2f}, largeur à mi-hauteur ≈ {lg:.0f} km")

K, OR, GR = "#222222", "#c0622b", "#e0a77f"
plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
for a, st, nm in [(ax[0], "faya", "Faya-Largeau (WRF : grille 27 km seulement)"), (ax[1], "ndjamena", "N'Djamena (WRF : grille 9 km)")]:
    c = res[st]; loc = (c.index.hour + 1) % 24
    for s, col, lab in [(c.vit, K, "observé (NOAA ISD)"), (c.vit_wrf, OR, "WRF")]:
        g = s.groupby(loc).mean(); a.plot(g.index, g.values, "o-", color=col, ms=4, label=lab)
    a.set(xlabel="heure locale", ylabel="vent à 10 m (m/s)", xticks=range(0, 24, 3), title=f"Vent, {nm}\n9–22 déc. 2022, heures communes"); a.legend(frameon=False)
a = ax[2]
for (nom, p), col in zip(prof.items(), [GR, OR, K]):
    a.plot(lats, p, color=col, lw=1.6, label=nom)
a.set(xlabel="latitude (°N), le long de 16,0° E", ylabel="épaisseur optique moyenne (9 h et 12 h UTC)", title="Largeur du panache en aval de Bodélé\n(coupe nord-sud à 16° E)")
a.legend(frameon=False)
fig.suptitle("La résolution joue-t-elle ? Test 2, fenêtre 5", y=1.03, fontsize=11.5)
fig.savefig(OUT / "fig_test_resolution.png", dpi=115, bbox_inches="tight"); print(OUT / "fig_test_resolution.png")
