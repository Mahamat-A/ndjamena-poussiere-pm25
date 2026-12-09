"""AOD de la poussière (550 nm) à N'Djamena : WRF-Chem (AFWA, GOCART ; ERA5, 9 km, MYNN) face à CAMS EAC4, 5–8 janvier 2021.
Bande AFWA : même calcul avec les coefficients du diagnostic VIS_DUST d'AFWA (sensibilité à l'optique)."""
import os
import glob, numpy as np, pandas as pd, netCDF4, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import aod_poussiere as ap
T = os.path.expanduser("~/WRF_RUNS/ndjamena_chem_test/")
C = os.path.expanduser("~/WRF_RUNS/ndjamena_fenetres/donnees/analyse_mesures/cams_eac4_ndjamena_2021-01.nc")
def serie(run, mee):
    t, v = [], []
    for f in sorted(glob.glob(T + run + "/wrfout_d02_*")):
        tt, a, la, lo = ap.aod_fichier(f, mee)
        j, i = np.unravel_index(((la - ap.ND[0]) ** 2 + (lo - ap.ND[1]) ** 2).argmin(), la.shape)
        t += tt; v += list(a[:, j, i])
    s = pd.Series(v, index=pd.DatetimeIndex(t)); return s[~s.index.duplicated()]
mie = ap.mee_bacs(); vis = np.array(ap.VIS_AFWA)
af, af_v, go = serie("wrf_era5_mynn9_afwa", mie), serie("wrf_era5_mynn9_afwa", vis), serie("wrf_era5_mynn9", mie)
with netCDF4.Dataset(C) as d:
    tc = pd.DatetimeIndex([pd.Timestamp(str(x), tz="UTC") for x in netCDF4.num2date(d["valid_time"][:], d["valid_time"].units)])
    cams = pd.DataFrame({"du": d["duaod550"][:, 0, 0], "tot": d["aod550"][:, 0, 0]}, index=tc)
p = slice("2021-01-06", "2021-01-08 23:00"); cams = cams[p]
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, a = plt.subplots(figsize=(12, 4.6))
a.fill_between(af[p].index, np.minimum(af[p], af_v[p]), np.maximum(af[p], af_v[p]), color="#c0622b", alpha=0.18, lw=0,
               label="AFWA, autre optique (coefficients VIS_DUST)")
a.plot(af[p].index, af[p], color="#c0622b", lw=2, label="WRF-Chem AFWA (Mie)")
a.plot(go[p].index, go[p], color="#9a9a9a", lw=1.6, label="WRF-Chem GOCART (Mie)")
a.plot(cams.index, cams.du, "o-", color="#1f5fa8", lw=1.6, ms=4, label="CAMS EAC4 : AOD poussière")
a.plot(cams.index, cams.tot, "o--", color="#1f5fa8", lw=1, ms=3, alpha=0.6, label="CAMS EAC4 : AOD totale")
a.set(ylabel="AOD à 550 nm", title="Épaisseur optique de la poussière au-dessus de N'Djamena, 6–8 janvier 2021 (WRF 9 km, ERA5, MYNN)")
a.legend(frameon=False, fontsize=8.5, loc="upper left", ncol=2)
fig.text(0.01, 0.01, "WRF-Chem en poussière seule ne calcule pas l'AOD : calcul après coup (Mie, bacs et indice 1,55+0,003i de WRF). "
         "CAMS : point de grille 12° N, 15° E, toutes les 3 h.", fontsize=8, color="#444")
fig.tight_layout(rect=[0, 0.03, 1, 1]); fig.savefig(T + "fig_aod_test.png", dpi=130)
for nom, s in [("AFWA", af), ("AFWA VIS", af_v), ("GOCART", go)]:
    x = s.reindex(cams.index); print(nom, "moy", round(x.mean(), 2), "r avec CAMS poussière", round(x.corr(cams.du), 2))
print("CAMS poussière moy", round(cams.du.mean(), 2), "totale", round(cams.tot.mean(), 2))
print(pd.DataFrame({"AFWA": af.reindex(cams.index), "GOCART": go.reindex(cams.index), "CAMS_du": cams.du}).resample("D").mean().round(2))
