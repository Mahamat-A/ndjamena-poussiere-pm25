"""SEVIRI Dust RGB pour la CARTE DES SOURCES (08/12/2026) : décembre à mars des saisons 2020-21 à 2024-25, à 09, 12 et 15 UTC,
en EXCLUANT tous les jours des 10 fenêtres d'évaluation (mise en route comprise) → la carte ne voit jamais les jours qu'on juge.
Même requête que seviri_horaire.sh (EUMETView WMS, sans compte). 4 téléchargements en parallèle au plus."""
import subprocess, datetime as dt
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
B = Path(__file__).resolve().parents[1]; D = B / "donnees/seviri_carte"
f = pd.read_csv(B / "fenetres.csv")
exclus = set()
for r in f.itertuples():
    for d in pd.date_range(r.mise_en_route, r.fin): exclus.add(d.date())
jours = [d.date() for s in range(2020, 2025) for d in pd.date_range(f"{s}-12-01", f"{s + 1}-03-31") if d.date() not in exclus]
taches = [(d, h) for d in jours for h in ("09", "12", "15")]
def get(t):
    d, h = t; out = D / f"dust_{d}_{h}.png"
    if out.exists() and out.stat().st_size > 1000: return 1
    url = (f"https://view.eumetsat.int/geoserver/ows?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=msg_fes:rgb_dust&STYLES=&CRS=EPSG:4326"
           f"&BBOX=3,3,25,29&WIDTH=780&HEIGHT=660&FORMAT=image/png&TIME={d}T{h}:00:00Z")
    for _ in range(3):
        subprocess.run(["curl", "-s", "-m", "90", "-o", str(out), url])
        if out.exists() and out.read_bytes()[:4] == b"\x89PNG": return 1
        out.unlink(missing_ok=True)
    return 0
print(f"{len(jours)} jours hors fenêtres, {len(taches)} images demandées", flush=True)
with ThreadPoolExecutor(4) as ex: ok = sum(ex.map(get, taches))
print(f"fini : {ok}/{len(taches)} images", flush=True)
