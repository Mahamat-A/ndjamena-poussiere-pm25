"""Poussière qui MANQUE aux bords de WRF (conditions aux limites chimiques nulles), chiffrée avec CAMS EAC4 — 08/12/2026.
Pour chaque fenêtre (période d'analyse, toutes les 3 h) :
  - AOD poussière CAMS et WRF (aod_poussiere_d01.nc) dans une bande de 1° le long de chaque bord intérieur du d01 ;
  - masse de colonne CAMS = AOD / MEE (MEE = 0,61–0,74 m²/g, celle de notre AOD WRF) ;
  - flux entrant = masse × vent normal entrant (moyenne 0–3 km de WRF sur la bande), × longueur du bord, sommé dans le temps (seulement
    les instants où le vent entre) → masse ENTRANTE manquante (Mt), comparée à l'émission WRF du domaine sur la même période ;
  - AOD poussière moyenne à N'Djamena (±0,5°) : CAMS contre WRF.
Ordre de grandeur (une seule MEE, pas de profil vertical CAMS). Aucune nouvelle simulation.
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
from scipy.interpolate import RegularGridInterpolator
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]; C = B / "donnees/cams_domaine"
RUNS = {"F1": (B / "runs_v2/2020-21_propre/wrf", "2021-01-06", "2021-01-19"), "F2": (B / "runs_v2/2020-21_poussiere/wrf", "2021-03-18", "2021-03-31"),
        "F3": (B / "runs_v2/2021-22_propre/wrf", "2021-12-19", "2022-01-01"), "F5": (B / "tests/2022-23_propre_A300_veg/wrf", "2022-12-09", "2022-12-22")}
MEE = (0.61, 0.68, 0.74); G = 9.81; R = 6.371e6
L, figdat = ["Poussière manquante aux bords du d01 (CAMS EAC4 contre WRF), période d'analyse de chaque fenêtre"], {}
for nom, (run, deb, fin) in RUNS.items():
    c = netCDF4.Dataset(C / f"cams_eac4_domaine_{nom}.nc"); ct = pd.to_datetime(netCDF4.num2date(c["valid_time"][:], c["valid_time"].units).astype(str))
    clat, clon, cdu = c["latitude"][:], c["longitude"][:], c["duaod550"][:]
    with netCDF4.Dataset(run / "aod_poussiere_d01.nc") as d:
        wt = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); wa = d["aod_poussiere_550"][:]; wla, wlo = d["lat"][:, 0], d["lon"][0, :]
    fs = sorted(glob.glob(str(run / "wrfout_d01_*")))
    with netCDF4.Dataset(fs[0]) as d:
        la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0])
    la1, lo1 = la[:, 0], lo[0, :]
    S, N, W, E = la1[0] + 0.3, la1[-1] - 0.3, lo1[0] + 0.3, lo1[-1] - 0.3        # bandes juste à l'intérieur de la zone de relaxation
    bords = {"nord": ("lat", N - 1, N, -1), "sud": ("lat", S, S + 1, +1), "ouest": ("lon", W, W + 1, +1), "est": ("lon", E - 1, E, -1)}
    ent = {b: np.zeros(3) for b in bords}; aodc = {b: [] for b in bords}; aodw = {b: [] for b in bords}; nd = []
    emis0 = emis1 = None
    for f in fs:
        with netCDF4.Dataset(f) as d:
            for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                ts = pd.Timestamp(t.replace("_", " "))
                if not (pd.Timestamp(deb) <= ts < pd.Timestamp(fin) + pd.Timedelta(days=1)) or ts not in ct:
                    continue
                if emis0 is None: emis0 = np.asarray(d["TOT_EDUST"][k], float)
                emis1 = np.asarray(d["TOT_EDUST"][k], float)
                z = (np.asarray(d["PH"][k]) + np.asarray(d["PHB"][k])) / G; z = 0.5 * (z[1:] + z[:-1]) - np.asarray(d["HGT"][k])[None]
                u = np.asarray(d["U"][k]); u = 0.5 * (u[..., 1:] + u[..., :-1]); v = np.asarray(d["V"][k]); v = 0.5 * (v[:, 1:] + v[:, :-1])
                bas = z < 3000
                um = np.where(bas, u, np.nan); vm = np.where(bas, v, np.nan); um = np.nanmean(um, 0); vm = np.nanmean(vm, 0)
                gc = RegularGridInterpolator((clat[::-1], clon), cdu[list(ct).index(ts)][::-1], bounds_error=False)
                gw = RegularGridInterpolator((wla, wlo), wa[wt.get_loc(ts)], bounds_error=False) if ts in wt else None
                for b, (ax_, a0, a1, sens) in bords.items():
                    m = ((la >= a0) & (la <= a1)) if ax_ == "lat" else ((lo >= a0) & (lo <= a1))
                    if ax_ == "lat":
                        m &= (lo >= W) & (lo <= E)
                    else:
                        m &= (la >= S) & (la <= N)
                    ac = gc((la[m], lo[m])); aodc[b].append(np.nanmean(ac))
                    if gw is not None: aodw[b].append(np.nanmean(gw((la[m], lo[m]))))
                    vn = (vm[m] if ax_ == "lat" else um[m]) * sens                  # > 0 : vers l'intérieur
                    longueur = (E - W) * np.pi / 180 * R * np.cos(np.radians(15)) if ax_ == "lat" else (N - S) * np.pi / 180 * R
                    for i, mee in enumerate(MEE):
                        masse = np.nanmean(ac) / mee                                 # g/m²
                        ent[b][i] += max(np.nanmean(vn), 0) * masse * longueur * 3 * 3600 / 1e12   # Mt sur 3 h
                nd.append((ts, float(gc((12.13, 15.05))), float(gw((12.13, 15.05))) if gw is not None else np.nan))
    dx = 27000.0; emis = float((emis1 - emis0).sum()) * dx * dx / 1e9
    tot = [sum(ent[b][i] for b in bords) for i in range(3)]
    ndd = pd.DataFrame(nd, columns=["t", "cams", "wrf"])
    L.append(f"\n{nom} ({deb} → {fin}) : émission WRF dans le domaine {emis:.1f} Mt ; poussière ENTRANTE manquante (CAMS) {tot[2]:.1f}–{tot[0]:.1f} Mt "
             f"(central {tot[1]:.1f}, soit {100 * tot[1] / emis:.0f} % de l'émission WRF)")
    for b in bords:
        L.append(f"   bord {b:5s} : AOD poussière CAMS {np.mean(aodc[b]):.2f}, WRF {np.mean(aodw[b]):.2f} ; entrée manquante {ent[b][1]:.1f} Mt")
    L.append(f"   N'Djamena : AOD poussière CAMS {ndd.cams.mean():.2f}, WRF {ndd.wrf.mean():.2f}")
    figdat[nom] = (emis, tot, {b: ent[b][1] for b in bords})
txt = "\n".join(L); print(txt); (B / "synthese/diag_bords_cams.txt").write_text(txt + "\n")
fig, ax = plt.subplots(figsize=(10, 5)); x = np.arange(len(figdat)); cols = {"nord": "#6b4c9a", "est": "#d4531a", "sud": "#2b6cb0", "ouest": "#7b9e3a"}
ax.bar(x - 0.2, [v[0] for v in figdat.values()], 0.35, color="#9a9a9a", label="émission de WRF dans le domaine")
bas = np.zeros(len(x))
for b in ("nord", "est", "sud", "ouest"):
    val = np.array([v[2][b] for v in figdat.values()]); ax.bar(x + 0.2, val, 0.35, bottom=bas, color=cols[b], label=f"entrée manquante, bord {b}"); bas += val
ax.errorbar(x + 0.2, [v[1][1] for v in figdat.values()], yerr=[[v[1][1] - v[1][2] for v in figdat.values()], [v[1][0] - v[1][1] for v in figdat.values()]], fmt="none", ecolor="k", capsize=5)
ax.set_xticks(x, list(figdat)); ax.set(ylabel="Mt sur la période d'analyse (14 jours)", title="Poussière qui devrait entrer par les bords (CAMS) face à ce que WRF émet")
ax.legend(fontsize=8, frameon=False); ax.spines[["top", "right"]].set_visible(False)
out = B / "synthese/fig_bords_cams.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
