"""Épaisseur optique de la poussière à 550 nm (AOD) calculée après coup à partir des sorties WRF-Chem.

Pourquoi après coup : avec chem_opt=401 (poussière seule), WRF-Chem 4.7.1 n'appelle jamais le module optique
(chem/chem_driver.F, condition « chem_opt /= DUST » avant optical_driver) ; aer_op_opt n'aurait aucun effet.

Méthode, cohérente avec WRF :
  - 5 bacs de poussière de WRF (phys/module_data_gocart_dust.F) : bornes 0,1–1 / 1–1,8 / 1,8–3 / 3–6 / 6–10 µm (rayon),
    densités 2500 / 2650 kg/m³ ;
  - indice de réfraction de la poussière de WRF dans le visible : 1,55 + 0,003 i (chem/module_data_rrtmgaeropt.F) ;
  - théorie de Mie (sphères, algorithme de Bohren et Huffman), masse supposée uniforme en ln r dans chaque bac ;
    efficacité d'extinction massique MEE_n (m²/g) = moyenne sur le bac de 3 Q_ext(r) / (4 ρ r) ;
  - AOD = Σ_niveaux Σ_bacs MEE_n × DUST_n (µg/kg) × ρ_air × 1e-6 × Δz.
Comparaison de contrôle : coefficients du diagnostic de visibilité VIS_DUST d'AFWA (chem/module_gocart_dust_afwa.F).

  aod_poussiere.py DOSSIER_RUN [DOMAINE=2]  ->  DOSSIER_RUN/aod_poussiere_d0N.nc (AOD 2D horaire) + série à N'Djamena (CSV)
"""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4

LAMBDA = 0.55e-6
M = complex(1.55, 0.003)
BORNES = [(0.1e-6, 1.0e-6), (1.0e-6, 1.8e-6), (1.8e-6, 3.0e-6), (3.0e-6, 6.0e-6), (6.0e-6, 10.0e-6)]
RHO_P = [2500.0, 2650.0, 2650.0, 2650.0, 2650.0]
VIS_AFWA = [1.470, 0.7877, 0.4623, 0.2429, 0.1387]     # m²/g, coefficients de VIS_DUST (×1e6 depuis m⁻¹/(µg/m³))
ND = (12.1348, 15.0557)


def qext(x, m=M):
    """Efficacité d'extinction de Mie pour une sphère (Bohren et Huffman, BHMIE)."""
    nstop = int(x + 4 * x ** (1 / 3) + 2)
    y = m * x
    nmx = int(max(nstop, abs(y)) + 15)
    d = np.zeros(nmx + 1, dtype=complex)
    for n in range(nmx, 0, -1):
        d[n - 1] = n / y - 1 / (d[n] + n / y)
    psi0, psi1 = np.cos(x), np.sin(x)
    chi0, chi1 = -np.sin(x), np.cos(x)
    xi1 = complex(psi1, -chi1)
    q = 0.0
    for n in range(1, nstop + 1):
        psi = (2 * n - 1) * psi1 / x - psi0
        chi = (2 * n - 1) * chi1 / x - chi0
        xi = complex(psi, -chi)
        an = ((d[n] / m + n / x) * psi - psi1) / ((d[n] / m + n / x) * xi - xi1)
        bn = ((m * d[n] + n / x) * psi - psi1) / ((m * d[n] + n / x) * xi - xi1)
        q += (2 * n + 1) * (an.real + bn.real)
        psi0, psi1, chi0, chi1, xi1 = psi1, psi, chi1, chi, xi
    return 2 / x ** 2 * q


def mee_bacs(npts=200):
    """MEE (m²/g) de chaque bac, masse uniforme en ln r."""
    out = []
    for (a, b), rho in zip(BORNES, RHO_P):
        r = np.exp(np.linspace(np.log(a), np.log(b), npts))
        k = np.array([3 * qext(2 * np.pi * ri / LAMBDA) / (4 * rho * ri) for ri in r])   # m²/kg
        out.append(np.trapezoid(k, np.log(r)) / np.log(b / a) / 1000.0)                  # m²/g
    return np.array(out)


def mee_bacs_kok(npts=300):
    """MEE (m²/g) de chaque bac, Mie pondérée par la distribution en volume de Kok (2011) à l'intérieur du bac
    (Ds = 3,4 µm, σs = 3,0, λ = 12 µm, valeurs du code AFWA) — amendement B du 13/12/2026 (PLAN_SUITE.md)."""
    from scipy.special import erf
    kok = lambda D: D * (1 + erf(np.log(D / 3.4e-6) / (np.sqrt(2) * np.log(3.0)))) * np.exp(-(D / 12e-6) ** 3)
    out = []
    for (a, b), rho in zip(BORNES, RHO_P):
        r = np.exp(np.linspace(np.log(a), np.log(b), npts)); w = kok(2 * r)
        k = np.array([3 * qext(2 * np.pi * ri / LAMBDA) / (4 * rho * ri) for ri in r])
        out.append(np.trapezoid(k * w, np.log(r)) / np.trapezoid(w, np.log(r)) / 1000.0)
    return np.array(out)


def aod_fichier(f, mee):
    """AOD 2D (temps, j, i) et heures d'un wrfout."""
    with netCDF4.Dataset(f) as d:
        temps = [pd.Timestamp("".join(x.astype(str)).replace("_", " "), tz="UTC") for x in d["Times"][:]]
        P = d["P"][:] + d["PB"][:]
        T = (d["T"][:] + 300) * (P / 1e5) ** 0.2857
        rho = P / (287.0 * T * (1 + 0.61 * d["QVAPOR"][:]))
        z = (d["PH"][:] + d["PHB"][:]) / 9.81
        dz = z[:, 1:] - z[:, :-1]
        ext = sum(mee[n] * d[f"DUST_{n + 1}"][:] for n in range(5)) * rho * 1e-6      # m⁻¹  (µg/kg × kg/m³ × 1e-6 g/µg × m²/g)
        aod = (ext * dz).sum(axis=1)
        la, lo = d["XLAT"][0], d["XLONG"][0]
    return temps, np.asarray(aod), la, lo


def main():
    run = Path(sys.argv[1]); dom = sys.argv[2] if len(sys.argv) > 2 else "2"
    import os
    optique = os.environ.get("OPTIQUE", "kok")                       # depuis le 13/12/2026 : « kok » ; ancienne : « uniforme »
    mee = mee_bacs_kok() if optique == "kok" else mee_bacs()
    print("optique :", optique)
    print("MEE 550 nm (m²/g), Mie      :", np.round(mee, 3))
    print("MEE VIS_DUST d'AFWA (m²/g)  :", VIS_AFWA)
    T, A = [], []
    for f in sorted(glob.glob(str(run / f"wrfout_d0{dom}_*"))):
        t, a, la, lo = aod_fichier(f, mee)
        T += t; A.append(a)
    A = np.concatenate(A); T = pd.DatetimeIndex(T)
    garde = ~T.duplicated(); A, T = A[garde], T[garde]
    j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape)
    s = pd.Series(A[:, j, i], index=T, name="aod_poussiere_550")
    s.to_csv(run / f"aod_poussiere_ndjamena_d0{dom}.csv")
    with netCDF4.Dataset(run / f"aod_poussiere_d0{dom}.nc", "w") as o:
        o.createDimension("temps", len(T)); o.createDimension("j", la.shape[0]); o.createDimension("i", la.shape[1])
        v = o.createVariable("temps", "f8", ("temps",)); v.units = "hours since 2000-01-01 00:00"
        v[:] = (T.tz_convert(None) - pd.Timestamp("2000-01-01")) / pd.Timedelta(hours=1)
        o.createVariable("lat", "f4", ("j", "i"))[:] = la; o.createVariable("lon", "f4", ("j", "i"))[:] = lo
        v = o.createVariable("aod_poussiere_550", "f4", ("temps", "j", "i"), zlib=True); v[:] = A
        v.long_name = "AOD poussière 550 nm, Mie, bacs et indice de WRF-Chem (1,55+0,003i)"
        o.mee_m2_par_g = mee; o.optique = optique
    print(run.name, f"d0{dom} : {len(T)} heures ; AOD à N'Djamena médiane {s.median():.2f}, max {s.max():.2f} ;"
          f" domaine max {A.max():.1f}")


if __name__ == "__main__":
    main()
