"""Série horaire à l'ambassade (d02) pour l'expérience C (chem_opt=300) : PM2.5 total WRF (PM2_5_DRY) et ses parts.
poussière = DUST_1 + 0,286 DUST_2 ; BC = BC1 + BC2 ; matière organique = 1,8 (OC1 + OC2) ; sulfate (ppmv → µg/m³, ×1,375 NH4) ;
toutes en µg/kg × ρ. Sortie : DOSSIER/serie_exp_c_d02.csv"""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
ND = (12.1348, 15.0557)
run = Path(sys.argv[1]); L = []
for f in sorted(glob.glob(str(run / "wrfout_d02_*"))):
    with netCDF4.Dataset(f) as d:
        la, lo = d["XLAT"][0], d["XLONG"][0]
        j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape)
        for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
            g = lambda v: float(d[v][k, 0, j, i])
            P = g("P") + g("PB"); T = (g("T") + 300) * (P / 1e5) ** 0.2857; rho = P / (287.0 * T * (1 + 0.61 * g("QVAPOR")))
            sulf = g("sulf") * 96.0 / 28.97 * 1e3 * 1.375 if "sulf" in d.variables else 0.0      # ppmv → µg/kg, ×1,375
            L.append({"t": pd.Timestamp(t.replace("_", " "), tz="UTC"), "pm25_wrf": g("PM2_5_DRY"),
                      "poussiere": (g("DUST_1") + 0.286 * g("DUST_2")) * rho, "bc": (g("BC1") + g("BC2")) * rho,
                      "mo": 1.8 * (g("OC1") + g("OC2")) * rho, "sulfate": sulf * rho, "p25": g("P25") * rho})
s = pd.DataFrame(L).drop_duplicates("t").set_index("t"); s.to_csv(run / "serie_exp_c_d02.csv"); print(s.describe().round(1).to_string())
