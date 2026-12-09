"""Diagnostic (b) : l'excès de WRF au-dessus de N'Djamena est-il dans la colonne, au sol, ou dans l'optique ?
Aux passages MODIS (Terra 9 h, Aqua 12 h UTC), boîte N'Djamena (11,6–12,6 N ; 14,5–15,5 E) :
 - colonne : AOD poussière WRF / AOD totale MODIS (mêmes pixels) ; sol : PM2.5 poussière WRF / PM2.5 mesuré (ambassade, ±1 h) ;
 - « sol par unité d'AOD » : PM2.5 / AOD, pour WRF (poussière/poussière) et pour l'observation (total/total) ;
 - profil WRF (d01, maille de N'Djamena) : masse de la colonne, part sous 1 km, hauteur du centre de masse ;
 - efficacité d'extinction massique de notre calcul d'AOD (AOD / masse de la colonne, m²/g ; poussière ≈ 0,3–0,9 attendu).
Aucune nouvelle simulation.
"""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyse_fenetre as af

B = Path(__file__).resolve().parents[1]
RUNS = {"F1 propre 2020-21": (B / "runs_v2/2020-21_propre/wrf", "2020-21_propre", "2021-01-06", "2021-01-19"),
        "F2 poussière 2020-21": (B / "runs_v2/2020-21_poussiere/wrf", "2020-21_poussiere", "2021-03-18", "2021-03-31"),
        "F3 propre 2021-22": (B / "runs_v2/2021-22_propre/wrf", "2021-22_propre", "2021-12-19", "2022-01-01"),
        "F5 propre 2022-23": (B / "tests/2022-23_propre_A300_veg/wrf", "2022-23_propre_A300_veg", "2022-12-09", "2022-12-22")}
ND = (12.1348, 15.0557); G = 9.81
lignes, profils = [], {}
for nom, (run, tag, deb, fin) in RUNS.items():
    md = af.modis(run, pd.date_range(deb, fin, freq="D")); md = md[md.zone == "ndjamena"].set_index("t")
    h = pd.read_csv(run / f"analyse_{tag}.csv", index_col=0, parse_dates=True)
    obs3 = h.obs_pm25.rolling("3h", center=True, min_periods=1).mean()
    pr = []
    for f in sorted(glob.glob(str(run / "wrfout_d01_*"))):
        with netCDF4.Dataset(f) as d:
            la, lo = d["XLAT"][0], d["XLONG"][0]; j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape)
            for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                ts = pd.Timestamp(t.replace("_", " "), tz="UTC")
                if not (pd.Timestamp(deb, tz="UTC") <= ts < pd.Timestamp(fin, tz="UTC") + pd.Timedelta(days=1)):
                    continue
                mut = d["MU"][k, j, i] + d["MUB"][k, j, i]
                dp = np.abs((d["C1H"][k] * mut + d["C2H"][k]) * d["DNW"][k])
                q = sum(np.asarray(d[f"DUST_{n}"][k, :, j, i], float) for n in range(1, 6)) * 1e-9
                z = (d["PH"][k, :, j, i] + d["PHB"][k, :, j, i]) / G; z = z - z[0]; zc = 0.5 * (z[1:] + z[:-1])
                m = q * dp / G                                                     # kg/m² par couche
                pr.append({"t": ts, "masse_g_m2": 1e3 * m.sum(), "part_sous_1km": m[zc < 1000].sum() / m.sum(),
                           "z_centre_m": (m * zc).sum() / m.sum(), "prof": m / np.diff(z)})   # kg/m³
    pr = pd.DataFrame(pr).set_index("t"); profils[nom] = (zc, np.mean(np.stack(pr.prof.values), 0) * 1e9)
    aod = pd.read_csv(run / "aod_poussiere_ndjamena_d01.csv", index_col=0, parse_dates=True).iloc[:, 0]
    pr["aod_wrf_maille"] = aod.reindex(pr.index)
    for t, r in md.iterrows():
        if t not in pr.index or t not in h.index:
            continue
        lignes.append({"fenetre": nom, "t": t, "modis": r.modis, "wrf_aod": r.wrf, "obs_pm": obs3.get(t), "wrf_pm": h.wrf_pm25_pous.get(t),
                       **pr.loc[t, ["masse_g_m2", "part_sous_1km", "z_centre_m", "aod_wrf_maille"]].to_dict()})
    profils[nom] += (pr.part_sous_1km.mean(), pr.z_centre_m.mean(), (pr.aod_wrf_maille / pr.masse_g_m2).median())
D = pd.DataFrame(lignes).dropna(subset=["obs_pm", "wrf_pm"])
L = ["Diagnostic (b), N'Djamena, aux passages MODIS (moyennes sur les passages communs)",
     f"{'fenêtre':22s} {'n':>3s} {'colonne WRF/MODIS':>17s} {'sol WRF/mesure':>14s} {'PM/AOD WRF':>11s} {'PM/AOD obs':>11s} {'sous 1 km':>9s} {'centre (m)':>10s} {'MEE m²/g':>9s}"]
for nom, g in D.groupby("fenetre", sort=False):
    zc, p, f1, zcm, mee = profils[nom]
    L.append(f"{nom:22s} {len(g):3d} {g.wrf_aod.mean() / g.modis.mean():17.2f} {g.wrf_pm.mean() / g.obs_pm.mean():14.2f} "
             f"{g.wrf_pm.mean() / g.wrf_aod.mean():11.0f} {g.obs_pm.mean() / g.modis.mean():11.0f} {100 * f1:8.0f}% {zcm:10.0f} {mee:9.2f}")
L.append("PM/AOD : µg/m³ de PM2.5 au sol par unité d'épaisseur optique (WRF : poussière/poussière ; obs : total/total).")
txt = "\n".join(L); print(txt); (B / "synthese/diag_colonne_sol.txt").write_text(txt + "\n"); D.to_csv(B / "synthese/diag_colonne_sol.csv")

coul = {"F1 propre 2020-21": "#2b6cb0", "F2 poussière 2020-21": "#d4531a", "F3 propre 2021-22": "#6b4c9a", "F5 propre 2022-23": "#7b9e3a"}
fig, ax = plt.subplots(1, 3, figsize=(17, 5.3))
for nom, g in D.groupby("fenetre", sort=False):
    ax[0].loglog(g.modis, g.wrf_aod, "o", color=coul[nom], ms=5, label=nom)
    ax[1].loglog(g.obs_pm, g.wrf_pm, "o", color=coul[nom], ms=5, label=nom)
    zc, p, *_ = profils[nom]; ax[2].plot(p, zc / 1000, color=coul[nom], lw=2, label=nom)
for a, tit, xl, yl in ((ax[0], "a) Colonne : épaisseur optique", "MODIS (total)", "WRF (poussière)"),
                       (ax[1], "b) Sol : PM2.5 (µg/m³)", "mesuré, ambassade (total)", "WRF (poussière)")):
    lim = a.get_xlim() + a.get_ylim(); lo_, hi_ = min(lim), max(lim)
    x = np.array([lo_, hi_]); a.plot(x, x, "k-", lw=0.8); a.fill_between(x, x / 2, x * 2, color="0.9")
    a.set(title=tit + " — gris : à un facteur 2", xlabel=xl, ylabel=yl); a.legend(fontsize=8, frameon=False)
ax[2].set(ylim=(0, 5), title="c) Profil moyen de poussière WRF au-dessus de N'Djamena", xlabel="concentration (µg/m³)", ylabel="hauteur au-dessus du sol (km)")
ax[2].legend(fontsize=8, frameon=False)
for a in ax: a.spines[["top", "right"]].set_visible(False)
fig.suptitle("Diagnostic (b) : où est l'excès de WRF à N'Djamena — dans la colonne ou au sol ? (passages MODIS)", fontsize=11.5)
out = B / "synthese/fig_diag_colonne_sol.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
