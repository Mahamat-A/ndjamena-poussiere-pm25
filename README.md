# Poussière désertique dans le PM2.5 de N'Djamena (Tchad) : observations et WRF-Chem

Étude indépendante fondée sur des données publiques. Elle n'a pas été relue par des pairs.

**Question.** Quelle part du PM2.5 mesuré à N'Djamena en saison sèche vient de la poussière désertique (Sahara, dépression
de Bodélé), et quelle part de la pollution locale (combustion, poussière soulevée en ville) ?

**Rapport :** [`rapport/rapport.md`](rapport/rapport.md).

## Résultats principaux

- **Par les seules observations** (PM2.5 de l'ambassade des États-Unis + observations météorologiques de l'aéroport,
  novembre–mars 2020–2025, 649 jours) : la poussière désertique fait **entre 39 % et 67 %** du PM2.5 en saison sèche.
  La part varie beaucoup d'un mois à l'autre (borne basse : 7 % en novembre, 53 % en février).
- **WRF-Chem** (27/9 km, ERA5, émission de poussière AFWA) retrouve la moyenne d'une fenêtre de mars 2021 (60 % pour
  55–80 % observés), mais **par compensation** : il manque presque toute la poussière des jours de brume et il exagère
  les épisodes, surtout la nuit. Le modèle ne sert donc pas à préciser le partage.
- **Ce qui a été corrigé :** répartition des sources pilotée par une carte d'argile peu fiable (l'erg du Djourab émettait
  3 à 5 fois plus que Bodélé par unité de surface), érodabilité qui ne distingue pas les vraies sources (remplacée par des poids tirés de SEVIRI),
  humidité du sol initiale négative, et définition du PM2.5 (coupure géométrique du modèle contre coupure aérodynamique du
  BAM-1020, qui surestimait la part désertique d'un facteur 1,3 à 2,2).
- **Ce qui a été écarté par un test :** la dérive de la circulation (le vent rappelé vers ERA5 ne change rien), le
  placement du panache pour les jours de brume, le dépôt, l'optique.
- **Ce qui reste :** pas de poussière aux bords du domaine, sources de l'est du Tchad absentes, pics de nuit, niveau
  absolu incertain d'un facteur 1,75 (MODIS contre CAMS), une seule station de mesure.

![Part désertique : observations contre modèle](figures/fig_fourchette_finale.png)

## Contenu

| Dossier | Contenu |
|---|---|
| `rapport/` | rapport (`rapport.md`) |
| `figures/` | figures citées dans le rapport |
| `synthese/` | résultats chiffrés (`.txt`, `.csv`, `.md`) écrits par les scripts ; `fiches/` : critères de chaque simulation |
| `scripts/` | scripts Python et shell : données, chaîne WRF-Chem, critères, diagnostics, figures ; `mesures/` : série de l'ambassade et CAMS |
| `donnees/` | série PM2.5 de l'ambassade (`ambassade_pm25_finale.csv`), METAR de l'aéroport, extraits NOAA ISD, CAMS EAC4 (point de N'Djamena et domaine), dates des fenêtres |
| `wrf/` | namelists de la simulation finale (avec et sans vent rappelé vers ERA5) et la ligne modifiée de WRF-Chem (`beta_sans_argile.patch`, `LISEZMOI_BETA.txt`) |

Les sorties de WRF-Chem (plusieurs dizaines de Go par fenêtre), les fichiers ERA5, les images SEVIRI et MODIS et
l'inventaire DACCIWA2 ne sont pas déposés : les scripts qui les produisent ou les téléchargent le sont.

## Reproduire

Python 3.12 (numpy, pandas, scipy, netCDF4, matplotlib, rasterio) ; WRF 4.7.1 / WRF-Chem 4.7.1 et WPS. Les scripts
attendent l'arborescence de travail d'origine (`donnees/`, `synthese/`, `runs_v2/`, `runs_v3/`, `tests/` au même niveau
que `scripts/`).

1. **Mesures :** `scripts/mesures/fusion_airnow.py`, `fusion_finale.py` (série de l'ambassade), `analyse_finale.py`,
   `comparer_cams.py` ; METAR et ISD : `metar_wrf.py`.
2. **Part désertique observée :** `part_desertique_observee.py` (borne basse), `borne_haute_observee.py` (borne haute).
3. **Observations satellitaires :** `modis_gibs.py`, `gradient_observe.py`, `seviri_frequence.py`.
4. **Carte des sources SEVIRI :** `seviri_carte_telecharger.py`, `construire_carte_seviri_B.py`,
   `controle_carte_hors_ligne.py`, `appliquer_erod_seviri.py`.
5. **Simulations :** `era5_fenetres.py` (clé Copernicus dans `~/.cdsapirc`), `enchainer_v3.py` (WPS, real, corrections
   des entrées, WRF-Chem, critères), `calage_alpha.py` (recalage sur MODIS), `enchainer_nudging.py` (vent rappelé vers ERA5).
6. **Évaluation et diagnostics :** `batterie_evaluation.py`, `critere_periodes.py`, `critere_fourchette.py`,
   `pm25_aerodynamique.py`, `eval_meteo_era5.py`, `eval_meteo_stations.py`, `bilan_nudging.py`, `diag_*.py`.
7. **Figures :** `figure_fourchette_finale.py` (figure principale), `figure_f2_v3.py` (série de F2).

Les règles de chaque test ont été écrites avant le calcul ; elles figurent dans l'en-tête du script correspondant.

## Licences

- Code (`scripts/`, `wrf/beta_sans_argile.patch`) : licence MIT (`LICENSE`).
- Texte, rapport et figures : licence Creative Commons Attribution 4.0 (CC BY 4.0).
- Données : conditions de chaque producteur. PM2.5 de l'ambassade : programme AirNow (US EPA, Département d'État des
  États-Unis), via OpenAQ et l'archive AirNow ; données préliminaires, non vérifiées par l'EPA. NOAA ISD : domaine
  public. METAR : Iowa Environmental Mesonet. CAMS EAC4 et ERA5 : contiennent des informations modifiées du Copernicus
  Atmosphere Monitoring Service et du Copernicus Climate Change Service (2026). MODIS : NASA GIBS. SEVIRI : © EUMETSAT
  (EUMETView). SoilGrids : ISRIC, CC BY 4.0.

## Citer

Mahamat Ali Ousmane (2026). *Poussière désertique dans le PM2.5 de N'Djamena (Tchad) : observations et WRF-Chem*
(version 1.0.0). Voir `CITATION.cff`.

Auteur : Mahamat Ali Ousmane — ORCID [0009-0009-6013-2834](https://orcid.org/0009-0009-6013-2834) — contact :
mahamatmoud@gmail.com
