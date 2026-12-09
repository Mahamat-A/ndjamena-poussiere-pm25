"""ERA5 (CDS) pour les 10 fenêtres WRF-Chem N'Djamena (../fenetres.csv).

Chaque fenêtre : de la mise en route (J-3) au lendemain de la fin (00 UTC), pas de 3 h, GRIB (Vtable.ECMWF).
Mêmes variables, niveaux et zone que le test (../../ndjamena_chem_test/scripts/telecharge_era5.py).
Tranches de 9 jours (limite de taille du CDS) : 2 tranches par fenêtre et par jeu, soit 40 requêtes.

Fonctionnement, sans jamais soumettre deux fois la même requête (une requête en cours par jeu, règle du CDS) :
  - une requête par jeu (pression, surface) à la fois, la suivante dès que la précédente est reçue ; l'identifiant de chaque job est
    écrit aussitôt dans ../era5/jobs.json ; si le CDS refuse (trop de requêtes en file), on réessaie
    au tour suivant ;
  - toutes les 2 min, on interroge les jobs ; on télécharge ceux qui sont prêts ;
  - quand les deux tranches d'une fenêtre sont là, on les met bout à bout (GRIB concaténable).
Relancer le script reprend où il en était (jobs.json + fichiers déjà reçus).
Clé lue dans ~/.cdsapirc, jamais affichée.
"""
import json, socket, time
from datetime import date, timedelta
from pathlib import Path

import pandas as pd
import urllib3.util.connection
urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET   # IPv6 instable ici
from ecmwf.datastores import Client

ICI = Path(__file__).resolve().parent
SORTIE = ICI.parent / "era5"
ETAT = SORTIE / "jobs.json"
ZONE = [28, 0, 0, 32]   # N, O, S, E : couvre d01 (3,6–24,9° N, 3,8–28,2° E) avec marge
HEURES = [f"{h:02d}:00" for h in range(0, 24, 3)]
TRANCHE = 9
NIVEAUX = ["1", "2", "3", "5", "7", "10", "20", "30", "50", "70", "100", "125", "150", "175", "200",
           "225", "250", "300", "350", "400", "450", "500", "550", "600", "650", "700", "750", "775",
           "800", "825", "850", "875", "900", "925", "950", "975", "1000"]
PRESSION = ["geopotential", "temperature", "u_component_of_wind", "v_component_of_wind",
            "relative_humidity", "specific_humidity"]
SURFACE = ["10m_u_component_of_wind", "10m_v_component_of_wind", "2m_temperature",
           "2m_dewpoint_temperature", "surface_pressure", "mean_sea_level_pressure",
           "skin_temperature", "sea_surface_temperature", "sea_ice_cover", "land_sea_mask",
           "geopotential", "snow_depth", "soil_temperature_level_1", "soil_temperature_level_2",
           "soil_temperature_level_3", "soil_temperature_level_4", "volumetric_soil_water_layer_1",
           "volumetric_soil_water_layer_2", "volumetric_soil_water_layer_3", "volumetric_soil_water_layer_4"]
JEUX = {"pl": ("reanalysis-era5-pressure-levels", PRESSION, {"pressure_level": NIVEAUX}),
        "sfc": ("reanalysis-era5-single-levels", SURFACE, {})}


def log(*m):
    print(time.strftime("%F %T"), *m, flush=True)


def taches():
    """{nom du morceau: (jeu, requête, fichier cible final)} et {cible: [morceaux]}."""
    t, cibles = {}, {}
    for f in pd.read_csv(ICI.parent / "fenetres.csv").itertuples():
        debut, fin = date.fromisoformat(f.mise_en_route), date.fromisoformat(f.fin) + timedelta(days=1)
        nom = f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}"
        for court, (jeu, variables, extra) in JEUX.items():
            cible = SORTIE / f"era5_{nom}_{court}.grib"
            cibles[cible] = []
            d = debut
            while d <= fin:
                b = min(d + timedelta(days=TRANCHE - 1), fin)
                morceau = cible.with_suffix(f".{d:%Y%m%d}.part")
                cibles[cible].append(morceau)
                t[morceau.name] = (jeu, {"product_type": ["reanalysis"], "variable": variables,
                                         "date": f"{d:%Y-%m-%d}/{b:%Y-%m-%d}", "time": HEURES,
                                         "area": ZONE, "data_format": "grib", **extra}, morceau)
                d = b + timedelta(days=1)
    return t, cibles


def main():
    rc = dict(l.split(":", 1) for l in Path.home().joinpath(".cdsapirc").read_text().splitlines() if ":" in l)
    client = Client(url=rc["url"].strip(), key=rc["key"].strip(), progress=False, maximum_tries=3)
    t, cibles = taches()
    jobs = json.loads(ETAT.read_text()) if ETAT.exists() else {}
    log(f"{len(t)} requêtes prévues, {len(jobs)} déjà soumises")
    while True:
        # 1) soumettre la suivante, une seule requête en cours par jeu de données (règle du CDS :
        #    au-delà, les requêtes sont rejetées, « Maximum number queued requests for this dataset »)
        occupes = {t[n][0] for n in jobs if not t[n][2].exists()
                   and not t[n][2].with_suffix("").with_suffix(".grib").exists()}
        for nom, (jeu, requete, morceau) in t.items():
            if nom in jobs or morceau.exists() or any(c.exists() and morceau in m for c, m in cibles.items()):
                continue
            if jeu in occupes:
                continue
            occupes.add(jeu)
            try:
                jobs[nom] = client.submit(jeu, requete).request_id
                ETAT.write_text(json.dumps(jobs, indent=1))
                log("soumis", nom, jobs[nom][:8])
            except Exception as e:
                log("refus du CDS, nouvel essai au prochain tour :", nom, str(e)[:150])
                break
        # 2) interroger et télécharger
        etats = {}
        for nom, job in jobs.items():
            morceau = t[nom][2]
            if morceau.exists() or t[nom][2].with_suffix("").with_suffix(".grib").exists():
                continue
            try:
                r = client.get_remote(job)
                st = r.status
                etats[st] = etats.get(st, 0) + 1
                if st == "successful":
                    partiel = morceau.with_name(morceau.name + ".dl")
                    r.download(str(partiel))
                    partiel.rename(morceau)
                    log("reçu", nom, f"{morceau.stat().st_size / 1e6:.0f} Mo")
                elif st in ("failed", "rejected", "dismissed", "deleted"):
                    log("ÉCHEC", nom, st, "— supprimé de jobs.json, sera resoumis")
                    del jobs[nom]; ETAT.write_text(json.dumps(jobs, indent=1))
                    break
            except Exception as e:
                log("erreur", nom, str(e)[:150])
        # 3) assembler les fenêtres complètes
        for cible, morceaux in cibles.items():
            if not cible.exists() and all(m.exists() for m in morceaux):
                with cible.open("wb") as s:
                    for m in morceaux:
                        s.write(m.read_bytes())
                for m in morceaux:
                    m.unlink()
                log("assemblé", cible.name, f"{cible.stat().st_size / 1e6:.0f} Mo")
        faits = sum(c.exists() for c in cibles)
        log(f"bilan : {faits}/{len(cibles)} fichiers assemblés ; jobs {etats}")
        if faits == len(cibles):
            log("FIN"); break
        time.sleep(120)


if __name__ == "__main__":
    main()
