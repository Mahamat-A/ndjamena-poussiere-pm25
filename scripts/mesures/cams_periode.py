"""CAMS EAC4 au-dessus de N'Djamena, une requête par an (2020–2025), même boîte que cams_test.py."""
import socket, urllib3.util.connection
urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET
from pathlib import Path
import cdsapi
cle = [l.split(":", 1)[1].strip() for l in Path.home().joinpath(".cdsapirc").read_text().splitlines() if l.startswith("key")][0]
c = cdsapi.Client(url="https://ads.atmosphere.copernicus.eu/api", key=cle, quiet=True)
for an, debut, fin in [(2020, "08-01", "12-31"), (2021, "01-01", "12-31"), (2022, "01-01", "12-31"),
                       (2023, "01-01", "12-31"), (2024, "01-01", "12-31"), (2025, "01-01", "03-31")]:
    sortie = f"cams_eac4_ndjamena_{an}.nc"
    if Path(sortie).exists():
        continue
    c.retrieve("cams-global-reanalysis-eac4", {
        "variable": ["particulate_matter_2.5um", "particulate_matter_10um",
                     "dust_aerosol_optical_depth_550nm", "total_aerosol_optical_depth_550nm"],
        "date": [f"{an}-{debut}/{an}-{fin}"],
        "time": ["00:00", "03:00", "06:00", "09:00", "12:00", "15:00", "18:00", "21:00"],
        "area": [12.6, 14.5, 11.6, 15.5], "data_format": "netcdf"}, sortie)
    print(sortie, "OK", flush=True)
