"""Recalage de dust_alpha (règle écrite le 08/12/2026 dans PLAN_SUITE.md AVANT les résultats).
c = AOD MODIS (Deep Blue, Terra 9 h / Aqua 12 h UTC) / AOD poussière WRF, moyennes sur 13–20 N, 10–24 E HORS N'Djamena ±1,5°,
mêmes passages, pixels avec ≥ 3 passages communs ; α_final = α_essai × c. Contrôle (non utilisé) : même rapport avec l'AOD poussière CAMS.
N'Djamena et le critère 9 ne servent jamais au recalage.
  calage_alpha.py DOSSIER_RUN_F2 ALPHA_ESSAI   ->  synthese/alpha_final_kok.txt   (optique de Kok depuis le 13/12/2026 ; valeur de la v1 : archive_v1/synthese/alpha_final.txt)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0, str(Path(__file__).resolve().parent))
import modis_gibs as mg

B = Path(__file__).resolve().parents[1]
run, a_essai = Path(sys.argv[1]), float(sys.argv[2]); deb, fin = "2021-03-18", "2021-03-31"
with netCDF4.Dataset(run / "aod_poussiere_d01.nc") as d:
    T = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = d["aod_poussiere_550"][:]; la, lo = d["lat"][:, 0], d["lon"][0, :]
tab, sm, sw, n = mg.table(), None, None, None
for j in pd.date_range(deb, fin, freq="D"):
    for sat, h in [("Terra", 9), ("Aqua", 12)]:
        p = mg.DOS / f"{sat}_DB_{j:%Y-%m-%d}.png"; ts = pd.Timestamp(f"{j:%Y-%m-%d} {h:02d}:00")
        if not p.exists() or ts not in T: continue
        mo, mla, mlo, *_ = mg.lire(p, tab)
        g = RegularGridInterpolator((la, lo), A[T.get_loc(ts)], bounds_error=False)
        LA, LO = np.meshgrid(mla, mlo, indexing="ij"); w = g((LA, LO)); q = np.isfinite(mo) & np.isfinite(w)
        if sm is None: sm, sw, n = np.zeros(mo.shape), np.zeros(mo.shape), np.zeros(mo.shape)
        sm[q] += mo[q]; sw[q] += w[q]; n[q] += 1
LA, LO = np.meshgrid(mla, mlo, indexing="ij")
zone = (LA >= 13) & (LA <= 20) & (LO >= 10) & (LO <= 24) & ~((LA >= 10.6) & (LA <= 13.6) & (LO >= 13.5) & (LO <= 16.5)) & (n >= 3)
c = sm[zone].sum() / sw[zone].sum()
# contrôle CAMS (même zone, mêmes heures)
cc = netCDF4.Dataset(B / "donnees/cams_domaine/cams_eac4_domaine_F2.nc"); ct = pd.to_datetime(netCDF4.num2date(cc["valid_time"][:], cc["valid_time"].units).astype(str))
clat, clon, cdu = cc["latitude"][:], cc["longitude"][:], cc["duaod550"][:]
CL, CO = np.meshgrid(clat, clon, indexing="ij"); cz = (CL >= 13) & (CL <= 20) & (CO >= 10) & (CO <= 24) & ~((CL >= 10.6) & (CL <= 13.6) & (CO >= 13.5) & (CO <= 16.5))
num = den = 0.0
for k, t in enumerate(ct):
    if pd.Timestamp(deb) <= t < pd.Timestamp(fin) + pd.Timedelta(days=1) and t.hour in (9, 12) and t in T:
        g = RegularGridInterpolator((la, lo), A[T.get_loc(t)], bounds_error=False); w = g((CL[cz], CO[cz]))
        ok = np.isfinite(w); num += cdu[k][cz][ok].sum(); den += w[ok].sum()
c_cams = num / den if den > 0 else np.nan
a_final = a_essai * c
(B / "synthese/alpha_final_kok.txt").write_text(f"{a_final:.6g}\n# α_essai {a_essai:.6g} ; c MODIS {c:.4f} ({int(zone.sum())} pixels) ; contrôle c CAMS {c_cams:.4f}\n")
print(f"α_essai {a_essai:.4g} ; c (MODIS, {int(zone.sum())} pixels) = {c:.3f} ; contrôle CAMS c = {c_cams:.3f} ; α_final = {a_final:.4g}")
