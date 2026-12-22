"""Météo de WRF contre ERA5, sur la même grille (d01, 27 km) — 09/12/2026.
Pourquoi : tous nos diagnostics renvoient à la météo (vent trop fort à Faya, panache décalé d'environ 100 km, épisode du 24/03
en retard, pics de nuit). Sans nudging, WRF peut s'éloigner d'ERA5 au fil des jours. On mesure cet écart sans nouveau calcul.
ERA5 : fichiers met_em (ERA5 interpolé sur la grille WRF par metgrid, toutes les 3 h), niveau 0 = 10 m, puis niveaux de pression.
WRF : sorties d01 toutes les 3 h ; vent 3D interpolé en ln(p) à 925 et 850 hPa. Les deux vents sont relatifs à la grille.
Fenêtres disponibles avec met_em : F2 (poussière, mars 2021) et F3 (propre, déc. 2021). Jours de mise en route (3 j) exclus du bilan,
mais gardés pour la dérive en fonction du jour de simulation.
ERA5 n'est pas la vérité, mais il assimile les observations : un écart qui grandit avec le temps signale une dérive de WRF.
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap

B = Path(__file__).resolve().parents[1]
FEN = {"F2 poussière (mars 2021)": (B / "runs_v3/2020-21_poussiere/met_em", B / "runs_v2/2020-21_poussiere/wrf", "2021-03-18", "2021-03-31"),
       "F3 propre (déc. 2021)": (B / "runs_v2/2021-22_propre/met_em", B / "runs_v2/2021-22_propre/wrf", "2021-12-19", "2022-01-01")}
REG = {"Bodélé": (16.0, 18.0, 16.5, 18.5), "around Faya": (16.5, 19.0, 18.5, 20.5),
       "trajet Bodélé→N'Djamena": (12.5, 16.0, 14.0, 17.0), "N'Djamena": (11.6, 12.6, 14.5, 15.5)}
NIV = {"10 m": None, "925 hPa": 92500.0, "850 hPa": 85000.0}


def interp_p(c, p, cible):
    """c, p : (nz, ny, nx), p décroissant vers le haut ; interpolation linéaire en ln p ; NaN hors colonne."""
    lp, lc = np.log(p), np.log(cible)
    k = (lp >= lc).sum(0) - 1                               # dernier niveau sous la cible
    ok = (k >= 0) & (k < p.shape[0] - 1); k = np.clip(k, 0, p.shape[0] - 2)
    a, b = np.take_along_axis(lp, k[None], 0)[0], np.take_along_axis(lp, k[None] + 1, 0)[0]
    ca, cb = np.take_along_axis(c, k[None], 0)[0], np.take_along_axis(c, k[None] + 1, 0)[0]
    out = ca + (cb - ca) * (lc - a) / (b - a)
    return np.where(ok, out, np.nan)


def era5(f):
    with netCDF4.Dataset(f) as d:
        U, V, P, ps = d["UU"][0], d["VV"][0], d["PRES"][0], d["PSFC"][0]
        U = 0.5 * (U[:, :, :-1] + U[:, :, 1:]); V = 0.5 * (V[:, :-1, :] + V[:, 1:, :])
        out = {"10 m": (np.asarray(U[0]), np.asarray(V[0]))}
        for n, pc in NIV.items():
            if pc is None: continue
            k = int(np.argmin(abs(P[1:, 0, 0] - pc))) + 1
            m = ps < pc + 2000                               # niveau sous terre ou trop près du sol : écarté
            out[n] = (np.where(m, np.nan, U[k]), np.where(m, np.nan, V[k]))
        return out


def lire(fen):
    met, run, deb, fin = fen
    E = {pd.Timestamp(Path(f).name[11:30].replace("_", " ")): f for f in glob.glob(str(met / "met_em.d01.*"))}
    R, LA, LO, t0 = [], None, None, None
    for f in sorted(glob.glob(str(run / "wrfout_d01_*"))):
        with netCDF4.Dataset(f) as d:
            if LA is None: LA, LO = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0])
            for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                t = pd.Timestamp(t.replace("_", " ")); t0 = t0 or t
                if t not in E: continue
                P = np.asarray(d["P"][k] + d["PB"][k]); U = np.asarray(d["U"][k]); V = np.asarray(d["V"][k])
                U = 0.5 * (U[:, :, :-1] + U[:, :, 1:]); V = 0.5 * (V[:, :-1, :] + V[:, 1:, :])
                w = {"10 m": (np.asarray(d["U10"][k]), np.asarray(d["V10"][k]))}
                for n, pc in NIV.items():
                    if pc is not None: w[n] = (interp_p(U, P, pc), interp_p(V, P, pc))
                R.append((t, (t - t0).total_seconds() / 86400, w, era5(E[t])))
    return R, LA, LO, pd.Timestamp(deb), pd.Timestamp(fin) + pd.Timedelta(days=1)


L = ["Vent WRF (d01) contre ERA5 (met_em), mêmes mailles, toutes les 3 h ; vitesse moyenne, biais de vitesse, écart vectoriel moyen (RMSE)"]
cartes, derive = {}, {}
for nom, fen in FEN.items():
    R, LA, LO, deb, fin = lire(fen)
    ev = [r for r in R if deb <= r[0] < fin]
    L.append(f"\n{nom} : {len(ev)} échéances évaluées (mise en route exclue)")
    for niv in NIV:
        sw = np.array([np.hypot(*r[2][niv]) for r in ev]); se = np.array([np.hypot(*r[3][niv]) for r in ev])
        dv = np.array([np.hypot(r[2][niv][0] - r[3][niv][0], r[2][niv][1] - r[3][niv][1]) for r in ev])
        h = np.array([r[0].hour for r in ev])
        if niv == "925 hPa": cartes[nom] = (LA, LO, np.nanmean(sw - se, 0))
        for reg, (a, b, c, e) in REG.items():
            m = (LA >= a) & (LA <= b) & (LO >= c) & (LO <= e)
            W, Er, D = sw[:, m], se[:, m], dv[:, m]
            if np.isnan(Er).all(): continue
            parts = []
            for lab, hh in (("nuit 00–03 UTC", (0, 3)), ("matin 06–09", (6, 9)), ("après-midi 12–15", (12, 15)), ("soir 18–21", (18, 21))):
                s = np.isin(h, hh); parts.append(f"{lab} {np.nanmean(W[s] - Er[s]):+.1f}")
            L.append(f"  {niv:8s} {reg:25s} ERA5 {np.nanmean(Er):4.1f}  WRF {np.nanmean(W):4.1f} m/s  biais {np.nanmean(W - Er):+.2f}  "
                     f"RMSE vect. {np.sqrt(np.nanmean(D ** 2)):.2f}  |  biais par moment : " + ", ".join(parts))
    # dérive : écart vectoriel à 925 hPa sur la zone source + trajet, en fonction du jour de simulation
    m = (LA >= 12.0) & (LA <= 19.0) & (LO >= 14.0) & (LO <= 20.5)
    j = np.array([r[1] for r in R]); D = np.array([np.sqrt(np.nanmean((r[2]["925 hPa"][0][m] - r[3]["925 hPa"][0][m]) ** 2 +
                                                                      (r[2]["925 hPa"][1][m] - r[3]["925 hPa"][1][m]) ** 2)) for r in R])
    derive[nom] = pd.Series(D, index=j).groupby(np.floor(j)).mean()
    L.append("  dérive (RMSE vectoriel 925 hPa, 12–19 N × 14–20,5 E) par jour de simulation : " +
             " ".join(f"j{int(k)} {v:.1f}" for k, v in derive[nom].items()))

txt = "\n".join(L); print(txt); (B / "synthese/eval_meteo_era5.txt").write_text(txt + "\n")

EN = {"F2 poussière (mars 2021)": "F2, dust storms (March 2021)", "F3 propre (déc. 2021)": "F3, little dust (Dec. 2021)"}   # textes de la figure en anglais
fig = plt.figure(figsize=(15, 5.2)); gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.9])
bornes = [-3, -2, -1, -0.5, 0.5, 1, 2, 3]
cm = ListedColormap(["#2c5d8f", "#5f8fbf", "#a9c4de", "#ffffff", "#f1b5a0", "#de7258", "#b3352a"])
cm.set_under("#173d63"); cm.set_over("#7a1d15"); norm = BoundaryNorm(bornes, cm.N)
for i, (nom, (LA, LO, b)) in enumerate(cartes.items()):
    a = fig.add_subplot(gs[i]); p = a.pcolormesh(LO, LA, b, cmap=cm, norm=norm, shading="auto")
    for reg, (y0, y1, x0, x1) in REG.items():
        a.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color="k", lw=0.8)
    for t_, x_, y_, ha_ in (("Bodélé", 16.3, 17.2, "right"), ("around Faya", 20.7, 17.8, "left"), ("path", 13.8, 14.3, "right"), ("N'Djamena", 15.7, 11.4, "left")): a.text(x_, y_, t_, fontsize=8, ha=ha_, va="center")
    a.plot(15.05, 12.13, "k*", ms=9); a.set_title(f"{EN[nom]}\nWRF − ERA5 wind speed at 925 hPa (m/s)", fontsize=10)
    a.set_xlim(8, 25); a.set_ylim(7, 23); a.set_aspect("equal")
fig.colorbar(p, ax=fig.axes[:2], orientation="horizontal", fraction=0.05, pad=0.08, ticks=bornes, extend="both")
a = fig.add_subplot(gs[2])
for (nom, s), c in zip(derive.items(), ("#b3352a", "#2c5d8f")):
    a.plot(s.index, s.values, "o-", color=c, ms=4, label=EN[nom])
a.axvline(3, color="0.6", ls="--", lw=0.8); a.text(3.1, a.get_ylim()[0], " start of evaluation", fontsize=8, color="0.4", va="bottom")
a.set_xlabel("simulation day"); a.set_ylabel("WRF–ERA5 vector wind difference at 925 hPa (m/s)")
a.set_title("WRF drift without nudging\n(source area and path, 12–19 N × 14–20.5 E)", fontsize=10)
a.set_ylim(top=8.4); a.legend(frameon=False, fontsize=8, loc="upper right"); a.spines[["top", "right"]].set_visible(False)
out = B / "synthese/fig_eval_meteo_era5.png"; fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
