"""Diagnostic (a) : quelle région source alimente la poussière de WRF à N'Djamena ?
Rétrotrajectoires 3D sur 72 h avec les vents de WRF d01 (U, V, W toutes les 3 h, interpolation linéaire en espace et en temps,
pas de 15 min, schéma de Heun), lâchées toutes les 3 h au-dessus de l'ambassade à 100, 500 et 1500 m au-dessus du sol.
Attribution : chaque fois qu'une trajectoire est dans la couche limite (z < PBLH) au-dessus d'une maille qui émet (TOT_EDUST
sur l'intervalle de 3 h), elle « charge » émission × durée ; la poussière de WRF à l'arrivée est répartie entre les régions au
prorata de ces charges. Ce qui n'est chargé nulle part en 72 h est classé « plus ancien / hors domaine ».
Indicatif (pas de traceurs marqués dans WRF) ; aucune nouvelle simulation.
"""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
from scipy.ndimage import map_coordinates
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]
RUNS = {"F1 propre 2020-21": (B / "runs_v2/2020-21_propre/wrf", "2020-21_propre", "2021-01-06", "2021-01-19"),
        "F2 poussière 2020-21": (B / "runs_v2/2020-21_poussiere/wrf", "2020-21_poussiere", "2021-03-18", "2021-03-31"),
        "F3 propre 2021-22": (B / "runs_v2/2021-22_propre/wrf", "2021-22_propre", "2021-12-19", "2022-01-01"),
        "F5 propre 2022-23": (B / "tests/2022-23_propre_A300_veg/wrf", "2022-23_propre_A300_veg", "2022-12-09", "2022-12-22")}
REG = {"Bodélé": (16, 17.8, 16.5, 19), "Djourab": (17.8, 20, 17, 21), "Kanem": (13, 16, 14, 18),
       "Mourdi": (15.5, 20, 21, 24), "Ténéré": (16, 20, 8, 14), "Niger/Nigeria": (12, 16, 8, 13), "Nord > 20 N": (20, 25, 5, 28)}
NOMS = list(REG) + ["reste du domaine", "plus ancien / hors domaine"]
ND = (12.1348, 15.0557); G = 9.81; DT = 900.0; NPAS = int(72 * 3600 / DT); HAUT = (100, 500, 1500)


def charger(run):
    fs = sorted(glob.glob(str(run / "wrfout_d01_*"))); C = {k: [] for k in "UVWZPEDT"}; temps = []
    for f in fs:
        with netCDF4.Dataset(f) as d:
            if not temps:
                la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0]); mf = np.asarray(d["MAPFAC_M"][0]); dx = d.DX
                hgt = np.asarray(d["HGT"][0])
            for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                ts = pd.Timestamp(t.replace("_", " "))
                if temps and ts <= temps[-1]:
                    continue
                temps.append(ts)
                u = np.asarray(d["U"][k], np.float32); C["U"].append(0.5 * (u[..., 1:] + u[..., :-1]))
                v = np.asarray(d["V"][k], np.float32); C["V"].append(0.5 * (v[:, 1:] + v[:, :-1]))
                w = np.asarray(d["W"][k], np.float32); C["W"].append(0.5 * (w[1:] + w[:-1]))
                zf = (np.asarray(d["PH"][k], np.float32) + np.asarray(d["PHB"][k], np.float32)) / G - hgt
                C["Z"].append(0.5 * (zf[1:] + zf[:-1])); C["D"].append(np.diff(zf, axis=0))
                C["P"].append(np.asarray(d["PBLH"][k], np.float32)); C["E"].append(np.asarray(d["TOT_EDUST"][k], np.float64))
                C["T"].append(sum(np.asarray(d[f"DUST_{n}"][k, :, :, :], np.float32) for n in range(1, 6)))
    C = {k: np.stack(v) for k, v in C.items()}
    E = np.diff(C["E"], axis=0, prepend=C["E"][:1]) / (3 * 3600.0)          # kg/m²/s sur l'intervalle (t-3h, t]
    return la, lo, mf, dx, pd.DatetimeIndex(temps), C, np.clip(E, 0, None)


def interp(F, it, wt, coords, order=1):
    a = map_coordinates(F[it], coords, order=order, mode="nearest")
    b = map_coordinates(F[min(it + 1, len(F) - 1)], coords, order=order, mode="nearest")
    return (1 - wt) * a + wt * b


res, traces = {}, {}
for nom, (run, tag, deb, fin) in RUNS.items():
    la, lo, mf, dx, T, C, E = charger(run)
    ny, nx = la.shape; nk = C["U"].shape[1]
    code = np.full((ny, nx), len(REG))
    for r, (p, q, a, b) in reversed(list(enumerate(REG.values()))):
        code[(la >= p) & (la <= q) & (lo >= a) & (lo <= b)] = r
    with netCDF4.Dataset(B / "runs_v2/2021-22_poussiere/wps/geo_em.d01.nc") as g:
        plafond = np.asarray(g["CLAYFRAC"][0]) >= 0.2                     # mailles où β d'AFWA est au plafond
    j0, i0 = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape)
    t0s = [t for t in T if pd.Timestamp(deb) <= t < pd.Timestamp(fin) + pd.Timedelta(days=1)]
    X, Y, K, ARR, HH = [], [], [], [], []
    for t in t0s:
        it = T.get_loc(t); zc = C["Z"][it, :, j0, i0]
        for h in HAUT:
            X.append(i0); Y.append(j0); K.append(np.interp(h, zc, np.arange(nk))); ARR.append(t); HH.append(h)
    X, Y, K = (np.array(v, float) for v in (X, Y, K)); n = len(X)
    sec = np.array([(t - T[0]).total_seconds() for t in ARR])
    conc = np.array([C["T"][T.get_loc(t)][int(round(k)), j0, i0] for t, k in zip(ARR, K)])   # poussière WRF à l'arrivée (µg/kg)
    charge = np.zeros((n, len(REG) + 1)); charge_pl = np.zeros((n, 2)); dehors = np.zeros(n, bool); chemin = np.zeros((NPAS + 1, n, 2)); chemin[0] = np.c_[X, Y]
    for s in range(NPAS):
        tt = sec - s * DT
        def vit(x, y, k, tt):
            ok = tt >= 0; tq = np.clip(tt, 0, None) / (3 * 3600.0); it = np.floor(tq).astype(int); wt = tq - it
            out = np.zeros((3, len(x)))
            for itu in np.unique(it):
                m = it == itu; co = np.vstack([k[m], y[m], x[m]]); co2 = np.vstack([y[m], x[m]])
                u = interp(C["U"], itu, wt[m], co); v = interp(C["V"], itu, wt[m], co); w = interp(C["W"], itu, wt[m], co)
                dz = interp(C["D"], itu, wt[m], co); m_ = map_coordinates(mf, co2, order=1, mode="nearest")
                out[:, m] = np.vstack([u * m_ / dx, v * m_ / dx, w / np.maximum(dz, 1.0)])
            out[:, ~ok] = 0.0
            return out
        v1 = vit(X, Y, K, tt)
        x1, y1, k1 = X - DT * v1[0], Y - DT * v1[1], np.clip(K - DT * v1[2], 0, nk - 1)
        v2 = vit(x1, y1, k1, tt - DT)
        Xn, Yn, Kn = X - 0.5 * DT * (v1[0] + v2[0]), Y - 0.5 * DT * (v1[1] + v2[1]), np.clip(K - 0.5 * DT * (v1[2] + v2[2]), 0, nk - 1)
        sort = (Xn < 0) | (Xn > nx - 1) | (Yn < 0) | (Yn > ny - 1) | (tt - DT < 0)
        dehors |= sort
        X, Y, K = np.where(dehors, X, Xn), np.where(dehors, Y, Yn), np.where(dehors, K, Kn)
        chemin[s + 1] = np.c_[X, Y]
        # charge : dans la couche limite au-dessus d'une maille qui émet
        tq = np.clip(tt - DT, 0, None) / (3 * 3600.0); it = np.minimum(np.ceil(tq).astype(int), len(T) - 1)
        jj, ii = np.clip(np.rint(Y).astype(int), 0, ny - 1), np.clip(np.rint(X).astype(int), 0, nx - 1)
        z = np.array([map_coordinates(C["Z"][a], [[k_], [y_], [x_]], order=1, mode="nearest")[0] for a, k_, y_, x_ in zip(it, K, Y, X)])
        pbl = C["P"][it, jj, ii]; em = E[it, jj, ii]
        actif = (~dehors) & (z < pbl) & (em > 0)
        np.add.at(charge, (np.where(actif)[0], code[jj[actif], ii[actif]]), em[actif] * DT)
        np.add.at(charge_pl, (np.where(actif)[0], plafond[jj[actif], ii[actif]].astype(int)), em[actif] * DT)
    tot = charge.sum(1)
    part = np.where(tot[:, None] > 0, charge / np.maximum(tot[:, None], 1e-30), 0.0)
    attrib = np.hstack([part * conc[:, None], np.where(tot > 0, 0.0, conc)[:, None]])
    tp = charge_pl.sum(1)
    df = pd.DataFrame(attrib, columns=NOMS)
    df["argile_plafond"] = np.where(tp > 0, charge_pl[:, 1] / np.maximum(tp, 1e-30), 0) * conc
    df["argile_sous_plafond"] = np.where(tp > 0, charge_pl[:, 0] / np.maximum(tp, 1e-30), 0) * conc
    df["emission_dom_plafond"] = float((E.sum(0) * plafond).sum() / E.sum(0).sum()); df["t"] = ARR; df["h"] = HH; df["conc"] = conc
    # jours où WRF dépasse la mesure (série d02 de l'analyse)
    a = pd.read_csv(run / f"analyse_{tag}.csv", index_col=0, parse_dates=True)
    jd = a[["obs_pm25", "wrf_pm25_pous"]].dropna().resample("D").mean(); exc = set(jd.index[jd.wrf_pm25_pous > jd.obs_pm25].date)
    df["exces"] = [t.date() in exc for t in ARR]
    res[nom] = df; traces[nom] = (chemin, la, lo, np.array(HH), E.sum(0) * 3 * 3600)
    print(nom, n, "trajectoires ;", f"{100 * dehors.mean():.0f} % sorties du domaine en moins de 72 h", flush=True)

L = ["Origine de la poussière WRF au-dessus de N'Djamena (rétrotrajectoires 72 h, 100/500/1500 m, pondérées par la concentration à l'arrivée)",
     "Part (%) de la poussière arrivée attribuée à chaque région ; « exc. » = jours où WRF dépasse la mesure totale à l'ambassade"]
L.append(f"{'':24s}" + "".join(f"{n[:11]:>12s}" for n in NOMS))
for nom, df in res.items():
    for lab, g in (("tous", df), ("exc.", df[df.exces]), ("100 m, tous", df[df.h == 100])):
        if len(g) == 0:
            continue
        p = 100 * g[NOMS].sum() / g[NOMS].sum().sum()
        L.append(f"{nom[:13] + ' ' + lab:24s}" + "".join(f"{x:12.0f}" for x in p))
L.append("\nPart de la poussière arrivée chargée au-dessus des mailles où β est au plafond (argile WRF ≥ 0,20), face à leur part de l'émission du domaine")
for nom, df in res.items():
    for lab, g in (("tous", df), ("exc.", df[df.exces])):
        if len(g):
            L.append(f"{nom:22s} {lab:5s} : {100 * g.argile_plafond.sum() / g.conc.sum():4.0f} % de la poussière arrivée "
                     f"(sous le plafond {100 * g.argile_sous_plafond.sum() / g.conc.sum():3.0f} %, non chargée {100 * g[NOMS[-1]].sum() / g.conc.sum():3.0f} %) ; "
                     f"part de l'émission du domaine au plafond {100 * df.emission_dom_plafond.iloc[0]:.0f} %")
txt = "\n".join(L); print(txt); (B / "synthese/retro_trajectoires.txt").write_text(txt + "\n")
pd.concat({k: v for k, v in res.items()}).to_csv(B / "synthese/retro_trajectoires.csv")

coulr = ["#d4531a", "#8c2d04", "#f0a35e", "#6b4c9a", "#2b6cb0", "#7fb3d5", "#7b9e3a", "#bdbdbd", "#efefef"]
fig = plt.figure(figsize=(18, 9.5)); gs = fig.add_gridspec(2, 4, height_ratios=[1.25, 1])
for c, (nom, (chemin, la, lo, HH, Etot)) in enumerate(traces.items()):
    a = fig.add_subplot(gs[0, c]); vmax = np.nanpercentile(Etot[Etot > 0], 99)
    em = np.where(Etot >= vmax / 4, Etot, np.nan)
    a.pcolormesh(lo, la, em, cmap="Oranges", vmin=vmax / 4, vmax=vmax, shading="auto")
    for (p, q, x0, x1) in REG.values():
        a.add_patch(plt.Rectangle((x0, p), x1 - x0, q - p, fill=False, ec="0.4", lw=0.6, ls="--"))
    for tr in range(0, chemin.shape[1], 2):
        if HH[tr] != 500:
            continue
        xs, ys = chemin[:, tr, 0], chemin[:, tr, 1]
        a.plot(np.interp(xs, np.arange(lo.shape[1]), lo[0]), np.interp(ys, np.arange(la.shape[0]), la[:, 0]), color="#2b6cb0", lw=0.4, alpha=0.5)
    a.plot(ND[1], ND[0], "k*", ms=10); a.set(xlim=(lo.min(), lo.max()), ylim=(la.min(), la.max()), title=nom, xlabel="trajectoires à 500 m ; orange : émission ≥ ¼ du max")
    a.tick_params(labelsize=7)
a = fig.add_subplot(gs[1, :]); lab, xs = [], 0
for nom, df in res.items():
    for sel, txt_ in ((df, "tous"), (df[df.exces], "jours d'excès")):
        if len(sel) == 0:
            continue
        p = 100 * sel[NOMS].sum() / sel[NOMS].sum().sum(); bas = 0
        for r, (nr, v) in enumerate(p.items()):
            a.bar(xs, v, 0.7, bottom=bas, color=coulr[r], edgecolor="white", lw=0.8, label=nr if xs == 0 else None)
            if v >= 6: a.text(xs, bas + v / 2, f"{v:.0f}", ha="center", va="center", fontsize=7.5)
            bas += v
        lab.append(f"{nom[:2]} {nom.split()[1]}\n{txt_}"); xs += 1
a.set_xticks(range(len(lab)), lab, fontsize=8); a.set_ylabel("% de la poussière WRF arrivée à N'Djamena")
a.legend(ncol=9, fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.13)); a.spines[["top", "right"]].set_visible(False)
fig.suptitle("Diagnostic (a) : d'où vient la poussière de WRF à N'Djamena ? Rétrotrajectoires WRF 72 h, pondérées par l'émission rencontrée", fontsize=12)
out = B / "synthese/fig_retro_trajectoires.png"; fig.savefig(out, dpi=100, bbox_inches="tight"); print(out)
