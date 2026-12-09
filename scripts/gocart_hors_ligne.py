"""Émission GOCART (dust_opt=1) calculée HORS LIGNE avec la météo du test 2 (fenêtre 5), pour savoir AVANT tout calcul WRF
si GOCART répartirait les émissions autrement qu'AFWA (06/12/2026).
Formule recopiée de chem/module_gocart_dust.F (source_du) et phys/module_data_gocart_dust.F, WRF-Chem 4.7.1 :
  u_ts0 = 0,13e-2·√(ρp g D / ρa)·√(1 + 0,006/(ρp g D^2,5)) / √(1,928·(1331·D^1,56 + 0,38)^0,092 − 1)   (unités CGS)
  u_ts  = u_ts0·(1,2 + 0,2·log10(max(1e-3, gwet))) si gwet < 0,5, sinon pas d'émission ; gwet = SMOIS(1)/porosité(ISLTYP)
  F_n   = C·s_n·EROD(classe(n))·U10²·(U10 − u_ts), C = 0,8e-9 kg s² m⁻⁵, s = (0,1 ; 0,25 ×4), classes (argile ; limon ×4)
Pas de dépendance à l'argile ni au sable du sol ; pas de masque de végétation dynamique (seulement celui contenu dans EROD).
Limite : météo des sorties d01 toutes les 3 h (les rapports entre régions comptent, pas les totaux absolus).
Comparé aux émissions AFWA réellement calculées dans le test 2.
"""
import os
import glob
from pathlib import Path
import numpy as np, netCDF4

T = Path(os.path.expanduser("~/WRF_RUNS/ndjamena_fenetres/tests/2022-23_propre_A300_veg/wrf"))
POR = np.array([0.339, 0.421, 0.434, 0.476, 0.476, 0.439, 0.404, 0.464, 0.465, 0.406, 0.468, 0.468, 0.439, 1.000, 0.200, 0.421, 0.468, 0.200, 0.339])
DEN = np.array([2500., 2650., 2650., 2650., 2650.]) * 1e-3          # g/cm3
DIAM = 2 * np.array([0.73e-6, 1.4e-6, 2.4e-6, 4.5e-6, 8.0e-6]) * 1e2  # cm
CLASSE = [2, 1, 1, 1, 1]                                             # indices Python : 3 (argile) -> 2, 2 (limon) -> 1
FRAC = [0.1, 0.25, 0.25, 0.25, 0.25]; C = 0.8e-9; G = 981.0
Z = {"Bodélé": (16, 17.8, 16.5, 19), "Djourab": (17.8, 20, 17, 21), "Kanem": (13, 16, 14, 18),
     "Niger/Nigeria": (12, 16, 8, 13), "N'Djamena ±1°": (11.1, 13.1, 14, 16), "Nord > 20 N": (20, 25, 5, 28)}

with netCDF4.Dataset(T / "wrfinput_d01") as d:
    la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0])
    erod = np.asarray(d["EROD"][0]); isl = np.asarray(d["ISLTYP"][0]).astype(int); terre = np.asarray(d["XLAND"][0]) < 1.5
por = POR[np.clip(isl, 1, 19) - 1]
E = np.zeros(la.shape)
fs = [f for f in sorted(glob.glob(str(T / "wrfout_d01_*"))) if "2022-12-09" <= Path(f).name[11:21] <= "2022-12-22"]
for f in fs:
    with netCDF4.Dataset(f) as d:
        for k in range(len(d.dimensions["Time"])):
            w = np.hypot(np.asarray(d["U10"][k]), np.asarray(d["V10"][k]))
            gw = np.asarray(d["SMOIS"][k, 0]) / por
            P = np.asarray(d["PSFC"][k]); Tk = np.asarray(d["T2"][k]); rhoa = P / (287.0 * Tk) * 1e-3   # g/cm3
            for n in range(5):
                u0 = 0.13e-2 * np.sqrt(DEN[n] * G * DIAM[n] / rhoa) * np.sqrt(1 + 0.006 / DEN[n] / G / DIAM[n] ** 2.5) \
                     / np.sqrt(1.928 * (1331.0 * DIAM[n] ** 1.56 + 0.38) ** 0.092 - 1.0)
                ut = np.where(gw < 0.5, np.maximum(0, u0 * (1.2 + 0.2 * np.log10(np.maximum(1e-3, gw)))), 100.0)
                F = C * FRAC[n] * erod[CLASSE[n]] * w ** 2 * (w - ut)
                E += np.where(terre & (F > 0), F, 0) * 3 * 3600 * 1e3        # g/m² sur 3 h
with netCDF4.Dataset(fs[0]) as a, netCDF4.Dataset(fs[-1]) as b:
    A = (np.asarray(b["TOT_EDUST"][-1]) - np.asarray(a["TOT_EDUST"][0])) * 1e3
dx = 27000.0
print(f"total domaine : GOCART hors ligne {E.sum()*dx*dx/1e12:.1f} Mt | AFWA test 2 {A.sum()*dx*dx/1e12:.1f} Mt (9–22/12)")
print(f"{'zone':15s} {'GOCART g/m²':>11s} {'part %':>7s} {'AFWA g/m²':>10s} {'part %':>7s}")
for z, (p, q, r, s) in Z.items():
    m = (la >= p) & (la <= q) & (lo >= r) & (lo <= s)
    print(f"{z:15s} {E[m].mean():11.1f} {100*E[m].sum()/E.sum():7.1f} {A[m].mean():10.1f} {100*A[m].sum()/A.sum():7.1f}")
mb = lambda X, z: X[(la >= Z[z][0]) & (la <= Z[z][1]) & (lo >= Z[z][2]) & (lo <= Z[z][3])].mean()
print(f"rapport Bodélé/Djourab : GOCART ×{mb(E,'Bodélé')/mb(E,'Djourab'):.2f} | AFWA ×{mb(A,'Bodélé')/mb(A,'Djourab'):.2f}")
print(f"rapport Bodélé/Kanem   : GOCART ×{mb(E,'Bodélé')/mb(E,'Kanem'):.2f} | AFWA ×{mb(A,'Bodélé')/mb(A,'Kanem'):.2f}")
np.savez_compressed(T.parent.parent.parent / "synthese/gocart_hors_ligne_f5.npz", gocart=E, afwa=A, lat=la, lon=lo)
