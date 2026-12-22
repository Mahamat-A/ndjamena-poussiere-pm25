"""Jours de brume de F2 (18–23/03/2021) : la poussière manquante peut-elle venir des bords du domaine ? — 09/12/2026, repris le 22/12/2026.
Version 2 (rapport v2.0) : AOD du modèle avec l'optique corrigée (Kok), alpha = 343,45 (synthese/alpha_final_kok.txt), bornes observées de fourchette_v3_jours.csv.
Constat : avec ou sans vent rappelé vers ERA5, WRF donne 1–24 µg/m³ de poussière à N'Djamena ces jours-là (observé 0–139).
Hypothèse : poussière ancienne entrée par les bords (conditions aux limites chimiques nulles dans WRF).
Aucune nouvelle simulation. Trois tests, toutes données indépendantes de la chimie de WRF :
  1) CAMS EAC4 (qui a des bords et toutes les sources) voit-il de la poussière à N'Djamena ces jours-là ? (AOD poussière, PM2.5)
  2) Rétrotrajectoires depuis N'Djamena avec le vent ERA5 (met_em, 925 et 850 hPa, isobares, toutes les 3 h, jusqu'au début
     des met_em le 15/03) : l'air sort-il du domaine d01 ? en combien d'heures ? avec quelle AOD poussière CAMS au point de sortie ?
  3) Carte : AOD poussière moyenne 18–23/03, CAMS contre WRF v3 (α_final), cadre du d01, trajectoires.
Limites : trajectoires 2D isobares (pas de mouvement vertical), relief ignoré, AOD = colonne (pas le sol).
  diag_brume_bords.py  ->  synthese/diag_brume_bords.txt, synthese/fig_diag_brume_bords.png
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
from scipy.ndimage import map_coordinates
from scipy.interpolate import RegularGridInterpolator
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]; ND = (12.1348, 15.0557)
MET = B / "runs_v3/2020-21_poussiere/met_em"; V3 = B / "runs_v3/2020-21_poussiere/wrf"
FAC = float((B / "synthese/alpha_final_kok.txt").read_text().split()[0]) / 368.705   # alpha recalé (optique de Kok) / alpha d'essai
BRUME = ("2021-03-18", "2021-03-23"); EPIS = ("2021-03-24", "2021-03-30")

# --- vent ERA5 (met_em) sur la grille d01, niveaux 925 et 850 hPa, centré sur les mailles de masse
fs = sorted(glob.glob(str(MET / "met_em.d01.*")))
T, U, V = [], {925: [], 850: []}, {925: [], 850: []}
for f in fs:
    with netCDF4.Dataset(f) as d:
        if not T:
            LA, LO, MF, DX = np.asarray(d["XLAT_M"][0]), np.asarray(d["XLONG_M"][0]), np.asarray(d["MAPFAC_M"][0]), d.DX
            P = d["PRES"][0][1:, 0, 0]
        T.append(pd.Timestamp(Path(f).name[11:30].replace("_", " ")))
        uu, vv = np.asarray(d["UU"][0]), np.asarray(d["VV"][0])
        for niv in (925, 850):
            k = int(np.argmin(abs(P - niv * 100))) + 1
            U[niv].append(0.5 * (uu[k, :, :-1] + uu[k, :, 1:])); V[niv].append(0.5 * (vv[k, :-1, :] + vv[k, 1:, :]))
T = pd.DatetimeIndex(T); ny, nx = LA.shape
U = {n: np.array(a) for n, a in U.items()}; V = {n: np.array(a) for n, a in V.items()}
j0 = np.interp(ND[0], LA[:, 0], np.arange(ny)); i0 = np.interp(ND[1], LO[0], np.arange(nx))


def vit(niv, t, j, i):
    """vent (indices de maille par seconde) au temps t (secondes depuis T[0]) et à la position (j, i)."""
    x = t / 10800.0; k = int(np.clip(np.floor(x), 0, len(T) - 2)); w = x - k
    out = []
    for A in (U[niv], V[niv]):
        a = (1 - w) * map_coordinates(A[k], [[j], [i]], order=1, mode="nearest")[0] + w * map_coordinates(A[k + 1], [[j], [i]], order=1, mode="nearest")[0]
        out.append(a)
    m = map_coordinates(MF, [[j], [i]], order=1, mode="nearest")[0]
    return out[1] * m / DX, out[0] * m / DX                     # dj/dt, di/dt


def retro(niv, arrivee, dt=900.0):
    """rétrotrajectoire RK2 ; renvoie la liste (temps, lat, lon) et l'instant de sortie du domaine (ou None)."""
    t = (arrivee - T[0]).total_seconds(); j, i = j0, i0; pts = [(arrivee, ND[0], ND[1])]
    while t > 0:
        a = vit(niv, t, j, i); jm, im = j - 0.5 * dt * a[0], i - 0.5 * dt * a[1]
        b = vit(niv, t - 0.5 * dt, jm, im); j, i, t = j - dt * b[0], i - dt * b[1], t - dt
        if not (0 <= j <= ny - 1 and 0 <= i <= nx - 1):
            la, lo = np.interp(np.clip(j, 0, ny - 1), np.arange(ny), LA[:, 0]), np.interp(np.clip(i, 0, nx - 1), np.arange(nx), LO[0])
            pts.append((T[0] + pd.Timedelta(seconds=t), la, lo)); return pts, T[0] + pd.Timedelta(seconds=t)
        pts.append((T[0] + pd.Timedelta(seconds=t), np.interp(j, np.arange(ny), LA[:, 0]), np.interp(i, np.arange(nx), LO[0])))
    return pts, None


# --- CAMS
c = netCDF4.Dataset(B / "donnees/cams_domaine/cams_eac4_domaine_F2.nc")
ct = pd.DatetimeIndex(pd.to_datetime(netCDF4.num2date(c["valid_time"][:], c["valid_time"].units).astype(str)))
clat, clon, cdu = np.asarray(c["latitude"][:]), np.asarray(c["longitude"][:]), np.asarray(c["duaod550"][:])
def cams_aod(t, la, lo):
    k = ct.get_indexer([pd.Timestamp(t).round("3h")])[0]
    if k < 0: return np.nan
    return float(RegularGridInterpolator((clat[::-1], clon), cdu[k][::-1], bounds_error=False)((la, lo)))
cp = netCDF4.Dataset(B / "donnees/cams_point/cams_eac4_ndjamena_2021.nc")
cpt = pd.DatetimeIndex(pd.to_datetime(netCDF4.num2date(cp["valid_time"][:], cp["valid_time"].units).astype(str)))
cams_nd = pd.DataFrame({"cams_aod_pous": np.asarray(cp["duaod550"][:, 0, 0]), "cams_pm25": np.asarray(cp["pm2p5"][:, 0, 0]) * 1e9}, index=cpt)

# --- WRF v3 : AOD poussière d01 (α_final)
with netCDF4.Dataset(V3 / "aod_poussiere_d01.nc") as d:
    wt = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); wa = np.asarray(d["aod_poussiere_550"][:]) * FAC
    wla, wlo = np.asarray(d["lat"][:, 0]), np.asarray(d["lon"][0, :])
wj, wi = np.abs(wla - ND[0]).argmin(), np.abs(wlo - ND[1]).argmin()
wrf_nd = pd.Series(wa[:, wj, wi], index=wt, name="wrf_aod_pous")

# --- 1) N'Djamena jour par jour
OB = pd.read_csv(B / "synthese/fourchette_v3_jours.csv", index_col=0, parse_dates=True)
J = pd.DataFrame({"BAM": OB.pm, "pous_obs_bas": OB.desert_bas, "pous_obs_haut": OB.desert_haut})
J = J.join(cams_nd.resample("D").mean()).join(wrf_nd.resample("D").mean()).loc["2021-03-18":"2021-03-31"]

# --- 2) trajectoires
TR, lignes = [], {}
for niv in (925, 850):
    for a in pd.date_range("2021-03-18", "2021-03-31 21:00", freq="3h"):
        pts, sortie = retro(niv, a)
        h = (a - sortie).total_seconds() / 3600 if sortie is not None else np.nan
        dispo = (a - T[0]).total_seconds() / 3600
        aod_s = cams_aod(sortie, pts[-1][1], pts[-1][2]) if sortie is not None else np.nan
        TR.append({"niv": niv, "arrivee": a, "jour": a.normalize(), "h_sortie": h, "h_dispo": dispo, "lat_s": pts[-1][1], "lon_s": pts[-1][2], "aod_cams_sortie": aod_s})
        lignes[(niv, a)] = pts
TR = pd.DataFrame(TR)

def resume(g):
    s = g.h_sortie
    return pd.Series({"arrivees": len(g), "sorties": int(s.notna().sum()), "h_sortie_med": s.median(),
                      "h_dispo_min": g.h_dispo.min(), "aod_cams_sortie": g.aod_cams_sortie.mean()})

L = ["Jours de brume de F2 : la poussière manquante peut-elle venir des bords du domaine ? (CAMS EAC4 + trajectoires ERA5, sans simulation)",
     f"WRF v3 ramené à α_final (×{FAC:.3f}). d01 : {LA.min():.1f}–{LA.max():.1f} N, {LO.min():.1f}–{LO.max():.1f} E.", "",
     "1) N'Djamena, moyennes journalières",
     J.round({"BAM": 0, "pous_obs_bas": 0, "pous_obs_haut": 0, "cams_aod_pous": 2, "cams_pm25": 0, "wrf_aod_pous": 2}).to_string(), ""]
for nom, (a, b) in (("brume 18–23/03", BRUME), ("épisodes 24–30/03", EPIS)):
    g = J.loc[a:b]
    L.append(f"   {nom} : AOD poussière CAMS {g.cams_aod_pous.mean():.2f} | WRF {g.wrf_aod_pous.mean():.2f} (rapport WRF/CAMS {g.wrf_aod_pous.mean() / g.cams_aod_pous.mean():.2f}) ; "
             f"PM2.5 CAMS {g.cams_pm25.mean():.0f} | BAM {g.BAM.mean():.0f} | poussière observée {g.pous_obs_bas.mean():.0f}–{g.pous_obs_haut.mean():.0f} µg/m³")
L += ["", "2) Rétrotrajectoires ERA5 depuis N'Djamena (toutes les 3 h ; remontée possible jusqu'au 15/03 00 UTC)"]
for niv in (925, 850):
    for nom, (a, b) in (("brume 18–23/03", BRUME), ("épisodes 24–30/03", EPIS)):
        g = TR[(TR.niv == niv) & (TR.jour >= a) & (TR.jour <= b)]; r = resume(g)
        L.append(f"   {niv} hPa, {nom} : {int(r.sorties)}/{int(r.arrivees)} trajectoires sortent du d01 ; durée médiane avant la sortie "
                 f"{r.h_sortie_med:.0f} h ; AOD poussière CAMS au point de sortie {r.aod_cams_sortie:.2f}")
    g = TR[(TR.niv == niv) & (TR.jour >= BRUME[0]) & (TR.jour <= BRUME[1])].dropna(subset=["h_sortie"]); e = pd.Series(np.select([g.lon_s >= LO.max() - 0.6, g.lat_s >= LA.max() - 0.6, g.lat_s <= LA.min() + 0.6], ["est", "nord", "sud"], "ouest")).value_counts()
    L.append(f"   {niv} hPa, 18–23/03, bord de sortie : " + ", ".join(f"{k} {v}" for k, v in e.items()))
    for jour, g in TR[(TR.niv == niv) & (TR.jour <= BRUME[1])].groupby("jour"):
        s = g.dropna(subset=["h_sortie"])
        bords = ", ".join(f"{la:.0f} N {lo:.0f} E" for la, lo in s[["lat_s", "lon_s"]].round(0).drop_duplicates().values[:3])
        L.append(f"      {jour:%d/%m} : {len(s)}/{len(g)} sortent (en {s.h_sortie.min():.0f}–{s.h_sortie.max():.0f} h) ; sorties vers {bords or '—'}" if len(s)
                 else f"      {jour:%d/%m} : aucune ne sort (remontée de {g.h_dispo.min():.0f}–{g.h_dispo.max():.0f} h restée dans le d01)")
txt = "\n".join(L); print(txt); (B / "synthese/diag_brume_bords.txt").write_text(txt + "\n")
TR.to_csv(B / "synthese/diag_brume_bords_trajectoires.csv", index=False)

# --- 3) figure
fig = plt.figure(figsize=(17, 11)); gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], wspace=0.35, hspace=0.3)
bornes = [0.1, 0.2, 0.3, 0.5, 0.75, 1.0]
cm = plt.get_cmap("YlOrBr", len(bornes)); cm.set_over("#4a1d05")
from matplotlib.colors import BoundaryNorm
norm = BoundaryNorm(bornes, cm.N)
kb = (ct >= BRUME[0]) & (ct < pd.Timestamp(BRUME[1]) + pd.Timedelta(days=1))
kw = (wt >= BRUME[0]) & (wt < pd.Timestamp(BRUME[1]) + pd.Timedelta(days=1))
cad = lambda a: a.plot([LO[0, 0], LO[0, -1], LO[-1, -1], LO[-1, 0], LO[0, 0]], [LA[0, 0], LA[0, -1], LA[-1, -1], LA[-1, 0], LA[0, 0]], "k--", lw=1)
for n, (tit, X, Y, Z) in enumerate((("CAMS EAC4", clon, clat, np.nanmean(cdu[kb], 0)), ("WRF-Chem (v3)", wlo, wla, np.nanmean(wa[kw], 0)))):
    a = fig.add_subplot(gs[0, n]); Zm = np.ma.masked_less(Z, bornes[0])
    p = a.pcolormesh(X, Y, Zm, cmap=cm, norm=norm, shading="auto"); cad(a); a.plot(ND[1], ND[0], "k*", ms=11)
    a.set(xlim=(3, 29), ylim=(3, 25.5), aspect="equal", title=f"{tit}\nmean dust AOD 18–23 March")
fig.colorbar(p, ax=fig.axes[:2], orientation="horizontal", fraction=0.04, pad=0.07, extend="max", label="dust AOD at 550 nm (nothing below 0.1)")
a = fig.add_subplot(gs[0, 2])
for (niv, t), pts in lignes.items():
    if niv != 925 or not (pd.Timestamp(BRUME[0]) <= t < pd.Timestamp(BRUME[1]) + pd.Timedelta(days=1)) or t.hour % 12: continue
    a.plot([p_[2] for p_ in pts], [p_[1] for p_ in pts], "-", color="#2c5d8f", lw=0.8, alpha=0.8)
    a.plot(pts[-1][2], pts[-1][1], "o", color="#2c5d8f", ms=3)
cad(a); a.plot(ND[1], ND[0], "k*", ms=11)
a.set(xlim=(3, 29), ylim=(3, 25.5), aspect="equal", title="Back-trajectories (ERA5 wind, 925 hPa)\narrivals 18–23 March at 00 and 12 UTC")
a = fig.add_subplot(gs[1, :2]); x = J.index + pd.Timedelta(hours=12); a.axvspan(pd.Timestamp(BRUME[0]), pd.Timestamp(BRUME[1]) + pd.Timedelta(days=1), color="#fff3c4", zorder=0)
a.plot(x, J.wrf_aod_pous, "o-", color="#d4531a", ms=6, lw=1.8, label="WRF-Chem (v3)"); a.plot(x, J.cams_aod_pous, "s-", color="#1f5fa8", ms=5, lw=1.8, label="CAMS EAC4")
a.set(ylabel="daily mean dust AOD at 550 nm", ylim=(0, None), title="Dust column over N'Djamena, day by day (yellow: before the storm)"); a.legend(fontsize=9, frameon=False, loc="upper left")
import matplotlib.dates as md
a.xaxis.set_major_locator(md.DayLocator(interval=2)); a.xaxis.set_major_formatter(md.DateFormatter("%d %b"))
a = fig.add_subplot(gs[1, 2])
g = TR[TR.niv == 925].groupby("jour").agg(sortie=("h_sortie", lambda s: 100 * s.notna().mean()), dispo=("h_dispo", "min"))
a.bar(g.index, g.sortie, color="#2c5d8f", width=0.8); a.set(ylabel="% of trajectories that left d01", ylim=(0, 105), title="Air coming from outside d01\n(925 hPa, by arrival day)")
a.xaxis.set_major_locator(md.DayLocator(interval=3)); a.xaxis.set_major_formatter(md.DateFormatter("%d %b"))
for a_ in fig.axes[:3] + fig.axes[4:]: a_.spines[["top", "right"]].set_visible(False)
fig.suptitle("Before the storm, 18–23 March 2021: where could the missing dust come from?", fontsize=12, y=0.95)
out = B / "synthese/fig_diag_brume_bords.png"; fig.savefig(out, dpi=100, bbox_inches="tight"); print(out)
