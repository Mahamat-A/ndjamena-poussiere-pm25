"""Cartes moyennes de l'épaisseur optique (550 nm) : MODIS Deep Blue (totale) et WRF (poussière), aux mêmes passages
(Terra 09 UTC, Aqua 12 UTC) et sur les mêmes pixels, par régime (fenêtres propres / tempêtes terminées). 04/12/2026.
Plus une coupe Bodélé → N'Djamena pour voir si la poussière diminue en route.
Sortie : ../synthese/fig_cartes_wrf_modis.png
"""
from pathlib import Path
import numpy as np, pandas as pd, netCDF4, matplotlib
from scipy.interpolate import RegularGridInterpolator
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, LogNorm, ListedColormap
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import modis_gibs as mg

ICI = Path(__file__).resolve().parent
RUNS, OUT = ICI.parent / "runs", ICI.parent / "synthese"
NDJ, BOD = (12.13, 15.05), (17.0, 18.0)
fen = pd.read_csv(ICI.parent / "fenetres.csv")
tab = mg.table()

acc = {}
for f in fen.itertuples():
    nom = f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}"
    run = RUNS / nom / "wrf"
    if not (run / "analyse.out").exists():
        continue
    reg = "tempête" if "pous" in nom else "propre"
    with netCDF4.Dataset(run / "aod_poussiere_d01.nc") as d:
        T = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = d["aod_poussiere_550"][:]
        la, lo = d["lat"][:], d["lon"][:]
    for j in pd.date_range(f.debut, f.fin, freq="D"):
        for sat, h in [("Terra", 9), ("Aqua", 12)]:
            p = mg.DOS / f"{sat}_DB_{j:%Y-%m-%d}.png"; ts = pd.Timestamp(f"{j:%Y-%m-%d} {h:02d}:00")
            if not p.exists() or ts not in T:
                continue
            mo, mla, mlo, *_ = mg.lire(p, tab)
            g = RegularGridInterpolator((la[:, 0], lo[0, :]), A[T.get_loc(ts)], bounds_error=False)
            LA, LO = np.meshgrid(mla, mlo, indexing="ij"); w = g((LA, LO))
            q = np.isfinite(mo) & np.isfinite(w)
            if reg not in acc:
                acc[reg] = {"m": np.zeros(mo.shape), "w": np.zeros(mo.shape), "n": np.zeros(mo.shape), "lat": mla, "lon": mlo, "fen": set()}
            acc[reg]["m"][q] += mo[q]; acc[reg]["w"][q] += w[q]; acc[reg]["n"][q] += 1; acc[reg]["fen"].add(nom)


def grossir(x, n, k=5):
    """Moyenne par blocs de k×k pixels (0,05° → 0,25°), pondérée par le nombre de passages."""
    H, W = (x.shape[0] // k) * k, (x.shape[1] // k) * k
    s = (x[:H, :W] * n[:H, :W]).reshape(H // k, k, W // k, k).sum((1, 3))
    c = n[:H, :W].reshape(H // k, k, W // k, k).sum((1, 3))
    return np.where(c >= 3 * k, s / np.maximum(c, 1), np.nan)


bornes = [0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0, 1.3]
seq = ListedColormap(plt.get_cmap("YlOrBr")(np.linspace(0.12, 0.95, len(bornes) - 1)))
seq.set_under((1, 1, 1, 0)); seq.set_over(plt.get_cmap("YlOrBr")(1.0))
plt.rcParams.update({"font.size": 9.5})
regs = [r for r in ("propre", "tempête") if r in acc]
fig, ax = plt.subplots(len(regs), 4, figsize=(19, 4.6 * len(regs)), gridspec_kw={"width_ratios": [1, 1, 1, 1.15]}, squeeze=False)
for i, r in enumerate(regs):
    a_ = acc[r]; n = a_["n"]
    M, Wm = a_["m"] / np.maximum(n, 1), a_["w"] / np.maximum(n, 1)
    Mg, Wg = grossir(M, n), grossir(Wm, n)
    lat = a_["lat"][: (len(a_["lat"]) // 5) * 5].reshape(-1, 5).mean(1); lon = a_["lon"][: (len(a_["lon"]) // 5) * 5].reshape(-1, 5).mean(1)
    for k, (Z, tit) in enumerate([(Mg, "MODIS Deep Blue, AOD totale"), (Wg, "WRF, AOD poussière")]):
        a = ax[i, k]
        im = a.pcolormesh(lon, lat, Z, cmap=seq, norm=BoundaryNorm(bornes, seq.N), shading="nearest")
        a.set_title(f"{'abcdefgh'[4*i+k]}) {tit} — saison {r}\n({len(a_['fen'])} fenêtres, mêmes passages et pixels)", fontsize=9.5)
        fig.colorbar(im, ax=a, shrink=0.8, extend="max", label="AOD 550 nm")
    a = ax[i, 2]
    im = a.pcolormesh(lon, lat, Wg / Mg, cmap="RdBu_r", norm=LogNorm(1 / 8, 8), shading="nearest")
    cb = fig.colorbar(im, ax=a, shrink=0.8, extend="both", label="WRF / MODIS")
    cb.set_ticks([1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8]); cb.set_ticklabels(["1/8", "1/4", "1/2", "1", "2", "4", "8"])
    a.set_title(f"{'abcdefgh'[4*i+2]}) Rapport WRF / MODIS — saison {r}\n(rouge : WRF trop fort ; blanc : juste)", fontsize=9.5)
    for a in ax[i, :3]:
        a.plot(NDJ[1], NDJ[0], "k*", ms=10); a.annotate("N'Djamena", (NDJ[1], NDJ[0]), xytext=(4, -10), textcoords="offset points", fontsize=8)
        a.plot(BOD[1], BOD[0], "k^", ms=7); a.annotate("Bodélé", (BOD[1], BOD[0]), xytext=(4, 4), textcoords="offset points", fontsize=8)
        a.plot([BOD[1], NDJ[1]], [BOD[0], NDJ[0]], "k--", lw=0.8)
        a.add_patch(plt.Rectangle((13, 15), 6, 3, fill=False, ec="k", lw=0.8))
        a.set(xlim=(8, 26), ylim=(6, 22)); a.set_aspect("equal")
    # coupe Bodélé → N'Djamena, au pas de 0,05° sur la grille fine
    s = np.linspace(0, 1, 60); cl, co = BOD[0] + s * (NDJ[0] - BOD[0]), BOD[1] + s * (NDJ[1] - BOD[1])
    gm = RegularGridInterpolator((a_["lat"][::-1], a_["lon"]), np.where(n >= 3, M, np.nan)[::-1], bounds_error=False, method="nearest")
    gw = RegularGridInterpolator((a_["lat"][::-1], a_["lon"]), np.where(n >= 3, Wm, np.nan)[::-1], bounds_error=False, method="nearest")
    km = s * 111 * np.hypot(NDJ[0] - BOD[0], (NDJ[1] - BOD[1]) * np.cos(np.radians(14.5)))
    vm = pd.Series(gm(np.c_[cl, co])).rolling(5, center=True, min_periods=2).mean()
    vw = pd.Series(gw(np.c_[cl, co])).rolling(5, center=True, min_periods=2).mean()
    a = ax[i, 3]
    a.plot(km, vm, color="#222222", lw=1.8, label="MODIS (totale)"); a.plot(km, vw, color="#c0622b", lw=1.8, label="WRF (poussière)")
    a.set(xlabel="distance depuis Bodélé (km)", ylabel="AOD 550 nm", ylim=(0, None),
          title=f"{'abcdefgh'[4*i+3]}) Coupe Bodélé → N'Djamena — saison {r}")
    a.annotate("Bodélé", (0, 0), xytext=(0, -28), textcoords="offset points", fontsize=8)
    a.legend(frameon=False); a.spines[["top", "right"]].set_visible(False)
    print(r, "rapport début/fin de coupe : MODIS", round(vm.iloc[2] / vm.iloc[-3], 2), "WRF", round(vw.iloc[2] / vw.iloc[-3], 2))
fig.suptitle("Épaisseur optique moyenne MODIS / WRF aux mêmes passages — cadre noir : boîte source Bodélé–Kanem", y=1.0, fontsize=11.5)
fig.tight_layout()
fig.savefig(OUT / "fig_cartes_wrf_modis.png", dpi=110, bbox_inches="tight")
print(OUT / "fig_cartes_wrf_modis.png")
