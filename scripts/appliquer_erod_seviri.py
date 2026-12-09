"""EROD × poids SEVIRI (synthese/poids_erod_seviri_dXX.npy) dans wrfinput_d01 / d02 — règle du 08/12/2026. Modifie sur place.
  appliquer_erod_seviri.py DOSSIER_RUN"""
import sys
from pathlib import Path
import numpy as np, netCDF4
B = Path(__file__).resolve().parents[1]; run = Path(sys.argv[1])
for dom in ("d01", "d02"):
    w = np.load(B / f"synthese/poids_erod_seviri_{dom}.npy")
    with netCDF4.Dataset(run / f"wrfinput_{dom}", "r+") as d:
        if getattr(d, "EROD_SEVIRI", "non") == "oui":
            print(dom, "déjà appliqué"); continue
        e = np.asarray(d["EROD"][0]); assert e.shape[1:] == w.shape, (e.shape, w.shape)
        d["EROD"][0] = e * w[None]; d.setncattr("EROD_SEVIRI", "oui")
        print(dom, f"EROD somme avant {e.sum():.1f} après {(e * w[None]).sum():.1f}")
