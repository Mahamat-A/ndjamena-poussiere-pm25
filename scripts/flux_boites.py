"""Bilan de poussière d'une boîte à partir des sorties WRF : masse entrée / sortie par chaque côté (flux horizontal
intégré sur la colonne), émission et dépôt implicite. Aucune nouvelle simulation.
Usage : python flux_boites.py <dossier wrf> <nom> <début AAAA-MM-JJ> <fin exclue AAAA-MM-JJ>
Flux par côté = somme sur la verticale de q·u·dp/g (q : DUST_1..5 en µg/kg d'air sec), × longueur de maille, × 3 h.
"""
import sys, glob
from pathlib import Path
import numpy as np, netCDF4
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

run, nom, debut, fin = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
BOITES = {"Niger/Nigeria": (12, 16, 8, 13), "N'Djamena ±1°": (11.1, 13.1, 14, 16)}
G = 9.81
fs = [f for f in sorted(glob.glob(str(run / "wrfout_d01_*"))) if debut <= Path(f).name[11:21] < fin]
with netCDF4.Dataset(fs[0]) as d:
    lat, lon = np.asarray(d["XLAT"][0][:, 0]), np.asarray(d["XLONG"][0][0, :])
    m = np.asarray(d["MAPFAC_M"][0]); DX = d.DX
    E0 = np.asarray(d["TOT_EDUST"][0], dtype=float)
with netCDF4.Dataset(sorted(glob.glob(str(run / "wrfout_d01_*")))[[Path(f).name[11:21] for f in sorted(glob.glob(str(run / "wrfout_d01_*")))].index(fin)]) as d:
    E1 = np.asarray(d["TOT_EDUST"][0], dtype=float)
idx = lambda v, a: int(np.abs(a - v).argmin())
res = {b: {c: [] for c in ("est", "nord", "ouest", "sud", "stock")} for b in BOITES}
temps = []
for f in fs:
    with netCDF4.Dataset(f) as d:
        nt = d["U"].shape[0]
        for t in range(nt):
            mut = np.asarray(d["MU"][t] + d["MUB"][t])
            dp = np.abs((np.asarray(d["C1H"][t])[:, None, None] * mut + np.asarray(d["C2H"][t])[:, None, None])
                        * np.asarray(d["DNW"][t])[:, None, None])                        # Pa par couche
            q = sum(np.asarray(d[f"DUST_{k}"][t], dtype=float) for k in range(1, 6)) * 1e-9  # kg/kg
            col = q * dp / G                                                              # kg/m² par couche
            U = np.asarray(d["U"][t]); V = np.asarray(d["V"][t])
            temps.append(f[-19:-9] + f" {3*t:02d}h")
            for b, (s, n, w, e) in BOITES.items():
                j0, j1, i0, i1 = idx(s, lat), idx(n, lat), idx(w, lon), idx(e, lon)
                dy = DX / m[j0:j1, i1]; dxn = DX / m[j1, i0:i1]
                # côté est : vent d'est (u<0) = entrée ; u sur la face i1 (décalée), poussière moyenne des deux mailles
                ce = 0.5 * (col[:, j0:j1, i1 - 1] + col[:, j0:j1, i1]); fe = -(ce * U[:, j0:j1, i1]).sum(0) * dy
                cw = 0.5 * (col[:, j0:j1, i0 - 1] + col[:, j0:j1, i0]); fw = (cw * U[:, j0:j1, i0]).sum(0) * (DX / m[j0:j1, i0])
                cn = 0.5 * (col[:, j1 - 1, i0:i1] + col[:, j1, i0:i1]); fn = -(cn * V[:, j1, i0:i1]).sum(0) * dxn
                cs = 0.5 * (col[:, j0 - 1, i0:i1] + col[:, j0, i0:i1]); fsu = (cs * V[:, j0, i0:i1]).sum(0) * (DX / m[j0, i0:i1])
                for c, v in (("est", fe), ("nord", fn), ("ouest", fw), ("sud", fsu)):
                    res[b][c].append(float(v.sum()) * 3 * 3600 / 1e9)                    # Mt entrés (>0) en 3 h
                res[b]["stock"].append(float((col[:, j0:j1, i0:i1].sum(0) * (DX / m[j0:j1, i0:i1]) ** 2).sum()) / 1e9)

lignes = [f"Bilan de poussière {nom}, {debut} → {fin} (exclu), d01. Positif = ENTRE dans la boîte (Mt sur la période)."]
for b, (s, n, w, e) in BOITES.items():
    j0, j1, i0, i1 = idx(s, lat), idx(n, lat), idx(w, lon), idx(e, lon)
    em = float(((E1 - E0)[j0:j1, i0:i1] * (DX / m[j0:j1, i0:i1]) ** 2).sum()) / 1e9
    r = {c: sum(v) for c, v in res[b].items() if c != "stock"}
    ent = {c: sum(max(x, 0) for x in res[b][c]) for c in ("est", "nord", "ouest", "sud")}
    lignes.append(f"\n{b} ({s}-{n} N, {w}-{e} E) : émission dans la boîte {em:.2f} Mt ; stock moyen {np.mean(res[b]['stock']):.3f} Mt")
    for c in ("est", "nord", "ouest", "sud"):
        lignes.append(f"  côté {c:5s} : net {r[c]:+7.2f} Mt   entrées seules {ent[c]:6.2f} Mt ({100*ent[c]/sum(ent.values()):4.1f} % des entrées)")
    net = sum(r.values()); dstock = res[b]["stock"][-1] - res[b]["stock"][0]
    lignes.append(f"  entrée nette par les côtés {net:+.2f} Mt ; variation du stock {dstock:+.3f} Mt ; "
                  f"donc dépôt + erreur ≈ {net + em - dstock:.2f} Mt")
texte = "\n".join(lignes); print(texte)
(run / "flux_boites.txt").write_text(texte + "\n")

fig, ax = plt.subplots(1, 2, figsize=(16, 5))
coul = {"est": "#d4531a", "nord": "#6b4c9a", "ouest": "#7b9e3a", "sud": "#2b6cb0"}
x = np.arange(len(temps))
for a, b in zip(ax, BOITES):
    for c in ("est", "nord", "ouest", "sud"):
        a.plot(x, np.cumsum(res[b][c]), color=coul[c], lw=2, label=f"côté {c}")
    a.axhline(0, color="0.6", lw=0.8)
    a.set_xticks(x[::16], [t[5:10] for t in temps[::16]])
    a.set_ylabel("masse entrée cumulée (Mt) ; négatif = sortie"); a.spines[["top", "right"]].set_visible(False)
    a.set_title(f"{b} : poussière entrée par chaque côté (cumul)", fontsize=10.5); a.legend(frameon=False, fontsize=9)
fig.suptitle(f"D'où vient la poussière de WRF — fenêtre {nom}, flux intégrés sur la colonne, d01", fontsize=11.5)
fig.tight_layout(); fig.savefig(run / f"fig_flux_boites_{nom}.png", dpi=105, bbox_inches="tight")
print("figure :", run / f"fig_flux_boites_{nom}.png")
