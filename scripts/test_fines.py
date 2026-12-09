"""Test sans calcul (04/12/2026) : la surestimation à N'Djamena vient-elle des particules fines ?

Hypothèse : si AFWA émet trop de fines (ou si elles ne se déposent pas assez), la source peut être juste (MODIS ×1,1–1,5)
alors que la ville reçoit trop de poussière, surtout en saison propre (poussière « vieille »).
On regarde, dans les sorties d02 (9 km) de chaque fenêtre terminée, toutes les 3 h :
  - la répartition de la masse entre les 5 classes AFWA (DUST_1 la plus fine … DUST_5 la plus grosse),
    au sol (1er niveau) et dans la colonne (charge en mg/m²) ;
  - dans les boîtes MODIS de analyse_fenetre.py : source Bodélé–Kanem (15–18 N, 13–19 E) et N'Djamena ±0,5°.
  - le « taux d'arrivée » par classe : charge en colonne à N'Djamena / charge à la source.
Sorties : ../synthese/test_fines.csv, ../synthese/fig_test_fines.png
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ICI = Path(__file__).resolve().parent
RUNS, OUT = ICI.parent / "runs", ICI.parent / "synthese"
BOITES = {"source": (15, 18, 13, 19), "ndjamena": (11.6, 12.6, 14.5, 15.5)}
fen = pd.read_csv(ICI.parent / "fenetres.csv")

lignes = []
for f in fen.itertuples():
    nom = f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}"
    if not (RUNS / nom / "wrf" / "analyse.out").exists():
        continue
    fichiers = [p for p in sorted(glob.glob(str(RUNS / nom / "wrf" / "wrfout_d02_*")))
                if f.debut <= Path(p).name[11:21] <= f.fin]
    for p in fichiers:
        with netCDF4.Dataset(p) as d:
            la, lo = d["XLAT"][0], d["XLONG"][0]
            masques = {z: (la >= a) & (la <= b) & (lo >= c) & (lo <= e) for z, (a, b, c, e) in BOITES.items()}
            for k in range(0, len(d.dimensions["Time"]), 3):
                P = d["P"][k] + d["PB"][k]
                T = (d["T"][k] + 300) * (P / 1e5) ** 0.2857
                rho = P / (287.0 * T * (1 + 0.61 * d["QVAPOR"][k]))                    # kg/m³
                z = (d["PH"][k] + d["PHB"][k]) / 9.81
                dz = np.diff(z, axis=0)                                                 # m
                for zn, m in masques.items():
                    r = {"fenetre": nom, "regime": "tempête" if "pous" in nom else "propre", "zone": zn}
                    for n in range(1, 6):
                        D = d[f"DUST_{n}"][k]                                           # µg/kg
                        r[f"sol_{n}"] = float((D[0] * rho[0])[m].mean())                # µg/m³
                        r[f"col_{n}"] = float(((D * rho * dz).sum(0))[m].mean() / 1e3)  # mg/m²
                    lignes.append(r)
    print(nom, len(fichiers), "fichiers", flush=True)

t = pd.DataFrame(lignes)
moy = t.groupby(["fenetre", "regime", "zone"]).mean().reset_index()
for niv in ("sol", "col"):
    tot = moy[[f"{niv}_{n}" for n in range(1, 6)]].sum(1)
    for n in range(1, 6):
        moy[f"part_{niv}_{n}_%"] = 100 * moy[f"{niv}_{n}"] / tot
    moy[f"pm25_sur_pm10_{niv}"] = (moy[f"{niv}_1"] + 0.286 * moy[f"{niv}_2"]) / (
        moy[f"{niv}_1"] + moy[f"{niv}_2"] + moy[f"{niv}_3"] + 0.87 * moy[f"{niv}_4"])
moy.to_csv(OUT / "test_fines.csv", index=False, float_format="%.4f")
ordre = [n for n in moy.fenetre.unique()]
src, ndj = moy[moy.zone == "source"].set_index("fenetre").loc[ordre], moy[moy.zone == "ndjamena"].set_index("fenetre").loc[ordre]
arrivee = pd.DataFrame({n: ndj[f"col_{n}"] / src[f"col_{n}"] for n in range(1, 6)})
pd.set_option("display.width", 220)
print("\nPart de chaque classe dans la masse en colonne (%) — source puis N'Djamena")
print(src[[f"part_col_{n}_%" for n in range(1, 6)]].round(1).to_string())
print(ndj[[f"part_col_{n}_%" for n in range(1, 6)]].round(1).to_string())
print("\nPart au sol (%) — N'Djamena"); print(ndj[[f"part_sol_{n}_%" for n in range(1, 6)]].round(1).to_string())
print("\nPM2.5/PM10 au sol : source", src.pm25_sur_pm10_sol.round(2).to_dict(), "\n                    N'Djamena", ndj.pm25_sur_pm10_sol.round(2).to_dict())
print("\nTaux d'arrivée (colonne N'Djamena / colonne source) par classe"); print(arrivee.round(3).to_string())
print("\nCharge totale en colonne (mg/m²) source / N'Djamena")
print(pd.DataFrame({"source": src[[f"col_{n}" for n in range(1, 6)]].sum(1), "ndjamena": ndj[[f"col_{n}" for n in range(1, 6)]].sum(1)}).round(0).to_string())

# ---- figure
K, OR, BL = "#222222", "#c0622b", "#3a6ea5"
coul = ["#5b2a0f", "#8f4a1e", "#c0622b", "#dc9a6a", "#f0cfb0"]
plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8), gridspec_kw={"width_ratios": [1.6, 1.6, 1.2]})
x = np.arange(len(ordre)); w = 0.38
for a, niv, tit in [(ax[0], "col", "a) Masse en colonne par classe de taille"), (ax[1], "sol", "b) Masse au sol par classe de taille")]:
    for j, (df, dx, lab) in enumerate([(src, -w / 2, "S"), (ndj, w / 2, "N")]):
        bas = np.zeros(len(ordre))
        for n in range(1, 6):
            v = df[f"part_{niv}_{n}_%"].values
            a.bar(x + dx, v, w * 0.95, bottom=bas, color=coul[n - 1],
                  label=(f"classe {n}" + (" (la plus fine)" if n == 1 else " (la plus grosse)" if n == 5 else "")) if j == 0 else None)
            bas += v
        for i in range(len(ordre)):
            a.text(x[i] + dx, 101, lab, ha="center", fontsize=8)
    a.set_xticks(x); a.set_xticklabels([n.replace("_", "\n") for n in ordre], fontsize=8.5)
    a.set(ylabel="% de la masse de poussière", ylim=(0, 108), title=tit + "\nS = source Bodélé–Kanem, N = N'Djamena")
ax[0].legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(1.05, -0.17), ncol=5)
a = ax[2]
for i, n in enumerate(ordre):
    a.plot(range(1, 6), arrivee.loc[n].values, "o-", color=OR if "pous" in n else BL, label=n)
a.set_yscale("log"); a.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2]); a.set_yticklabels(["0,5", "0,6", "0,7", "0,8", "0,9", "1", "1,2"])
a.minorticks_off(); a.axhline(1, color="#8a8a8a", lw=0.8, ls="--"); a.set_xticks(range(1, 6)); a.set_xticklabels(["1\nfine", "2", "3", "4", "5\ngrosse"])
a.set(xlabel="classe de taille", ylabel="colonne N'Djamena / colonne source",
      title="c) Ce qui « arrive » à N'Djamena, par taille\n(orange : tempête, bleu : propre)")
a.legend(frameon=False, fontsize=7.5)
fig.suptitle("Test des particules fines — sorties WRF-Chem d02 (9 km), AFWA, fenêtres terminées, toutes les 3 h",
             y=1.03, fontsize=11.5)
fig.savefig(OUT / "fig_test_fines.png", dpi=120, bbox_inches="tight")
print(OUT / "fig_test_fines.png")
