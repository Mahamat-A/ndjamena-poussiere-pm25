"""CAMS EAC4 sur le domaine d01 (3–25 N, 3,5–28,5 E) pour F1, F2, F3, F5 (mise en route comprise) : AOD poussière et totale 550 nm.
Sert à chiffrer la poussière qui manque aux bords de WRF (conditions aux limites chimiques nulles). 08/12/2026."""
import socket, urllib3.util.connection
urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET
from pathlib import Path
import cdsapi
cle = [l.split(":", 1)[1].strip() for l in Path.home().joinpath(".cdsapirc").read_text().splitlines() if l.startswith("key")][0]
c = cdsapi.Client(url="https://ads.atmosphere.copernicus.eu/api", key=cle, quiet=True)
for nom, deb, fin in [("F1", "2021-01-03", "2021-01-19"), ("F2", "2021-03-15", "2021-03-31"), ("F3", "2021-12-16", "2022-01-01"), ("F5", "2022-12-06", "2022-12-22")]:
    sortie = f"cams_eac4_domaine_{nom}.nc"
    if Path(sortie).exists(): continue
    c.retrieve("cams-global-reanalysis-eac4", {"variable": ["dust_aerosol_optical_depth_550nm", "total_aerosol_optical_depth_550nm"],
               "date": [f"{deb}/{fin}"], "time": ["00:00", "03:00", "06:00", "09:00", "12:00", "15:00", "18:00", "21:00"],
               "area": [25, 3.5, 3, 28.5], "data_format": "netcdf"}, sortie)
    print(sortie, "OK", flush=True)
