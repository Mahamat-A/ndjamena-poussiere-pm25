# Desert dust in N'Djamena (Chad) PM2.5: observations and WRF-Chem

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25018306.svg)](https://doi.org/10.5281/zenodo.25018306)

**Question.** What share of the PM2.5 measured in N'Djamena in the dry season comes from desert dust (Sahara, Bodélé
Depression), and what share from local pollution (combustion, dust raised in the city)?

**Report:** [`report/report.md`](report/report.md). Version 2.0.0 replaces versions 1.0.0 to 1.0.2, which contained errors; what changed is in Section 10 of the report.

## Main results

- **From observations alone** (US Embassy PM2.5 and airport weather reports, November–March 2020–2025, 639 days),
  desert dust makes up **between 35 % and 71 %** of PM2.5.
  If a single figure is needed: **about half** (53 %, the middle of the range, ±18 points). This is a convention, not a measurement (report, Section 4.5).
  The share changes with the month: 7–58 % in November, 49–76 % in February.
- **The limits depend on how a dust day is defined.** Other reasonable choices move the lower limit between 24 and 46 % and the upper limit between 66 and 75 %.
  Our definition was adopted after an audit of a first draft, not fixed in advance (report, Sections 4.1 and 10).
- **PM2.5 is very high:** 93 µg/m³ on average, 136 µg/m³ from November to April.
- **WRF-Chem does not narrow the range** (27/9 km, ERA5, AFWA dust emission). In March 2021, simulated dust is 88 % of measured PM2.5
  against 59–84 % observed, but 38 to 105 % with other defensible choices, and it is within the observed range on none of the nine dust days.
  No model-based share is given.
- **Useful to other users:** with the clay map shipped with WRF, AFWA makes an area north of Faya-Largeau emit 3 to 5 times more dust per km² than Bodélé;
  AFWA puts about 2.5 times more mass in its finest size bin than the distribution of Kok (2011) integrated over that bin;
  and the PM2.5 of WRF-Chem overestimates dust PM2.5 by a factor of about 1.6 to 2.4 compared with a BAM-1020 (aerodynamic cut-off).
- **What remains open:** too much simulated dust over Bodélé and too little in the east, a plume that arrives at night and too concentrated,
  an amount of dust that differs by a factor of about 1.75 between MODIS and CAMS, a single PM2.5 station.

![Desert share: observations and model](figures/fig_fourchette_finale.png)

## Contents

| Folder | Content |
|---|---|
| `report/` | report (`report.md`) |
| `figures/` | figures of the report |
| `synthese/` | numerical results (`.txt`, `.csv`) written by the scripts |
| `scripts/` | Python and shell scripts: data, WRF-Chem chain, criteria, diagnostics, figures; `mesures/`: Embassy series, its clock, and CAMS |
| `donnees/` | Embassy PM2.5 (`ambassade_pm25_finale.csv`, UTC, end of the hour) and the raw files it is made from (`brut/`), N'Djamena airport reports (`isd/ndjamena_complet/`, NOAA ISD), other ISD and METAR extracts, CAMS EAC4 (N'Djamena and domain), window dates |
| `wrf/` | namelists of the two v3 runs (with and without nudging) and the modified line of WRF-Chem |
| `archive_v1/` | scripts, results and figure of versions 1.0.x (and one draft of version 2) replaced by this version. **Do not use these numbers.** |

**Language.** The report, this README, the figures and the citation file are in English. Folder and file names, code
comments and raw result files are in French: `donnees` = data, `synthese` = results, `fenêtre` = window, `poussière` = dust,
`jour clair` = clear day, `borne basse / haute` = lower / upper limit, `fourchette` = range.
In older scripts and result files, `Djourab` means the area north of Faya-Largeau (17.8–20° N, 17–21° E). The name is wrong: the Djourab lies further south.

## Reproducing the observed range (main result)

Python 3.12 with numpy, pandas, xarray, netCDF4 and matplotlib. Everything needed is in this repository.

```bash
python scripts/mesures/fusion_finale.py       # hourly series, from the raw files
python scripts/mesures/verifier_horloge.py    # check of its clock (Section 2.1)
python scripts/fourchette_observee_v3.py      # range 35–71 %, and all other choices of Section 4.3
python scripts/chiffre_unique.py              # single figure, 53 % (Section 4.5)
python scripts/test_niveau_local.py           # Sections 4.1 and 4.4
python scripts/complements_observations.py    # CAMS by type of day, visibility by window, daily cycle
python scripts/statistiques_pm25.py           # levels, seasons, CAMS
python scripts/fumees_novembre.py             # smoke in CAMS (Section 4.5)
python scripts/figures_rapport_v2.py          # Figures 3, 4, 8 and 9 (written to synthese/)
```

## Reproducing the rest

WRF 4.7.1 / WRF-Chem 4.7.1 and WPS. The scripts expect the original working layout (`runs_v2/`, `runs_v3/`, `tests/` next to `scripts/`).
The WRF-Chem outputs (several tens of GB per window), the ERA5 files and the SEVIRI and MODIS images are not deposited;
the scripts that produce or download them are. They also use scipy, cartopy, rasterio, Pillow, cdsapi, ecmwf-datastores-client and urllib3.

1. **Embassy series:** `scripts/mesures/recup_airnow.sh` (download), `fusion_finale.py` (`fusion_airnow.py` is an earlier step, no longer used).
2. **Satellites:** `modis_gibs.py`, `gradient_observe.py`, `seviri_frequence.py`.
3. **Source map:** `seviri_carte_telecharger.py`, `construire_carte_seviri_B.py`, `controle_carte_hors_ligne.py`, `appliquer_erod_seviri.py`.
4. **Simulations:** `era5_fenetres.py` (Copernicus key in `~/.cdsapirc`), `enchainer_v3.py`, `aod_poussiere.py`, `calage_alpha.py` (rescaling on MODIS), `enchainer_nudging.py`.
5. **Model results of the report:** `resultats_modele_v2.py`, `criteres_rapport_v2.py`, `sensibilite_part_modele.py`, `controles_entrees_modele.py`, `bords_jours_de_brume.py`, `diag_brume_bords.py`,
   `pm25_aerodynamique.py`, `eval_meteo_era5.py`, `eval_meteo_stations.py`, `batterie_evaluation.py`, `critere_periodes.py`.

`enchainer_v2.py`, `enchainer_v3.py` and `enchainer_nudging.py` call two scripts and read one file that are now in `archive_v1/`
(`scripts/critere_fourchette.py`, `scripts/bilan_nudging.py`, `synthese/alpha_final.txt`). They are kept as they were run.

## Licences

- Code (`scripts/`, `wrf/beta_sans_argile.patch`): MIT licence (`LICENSE`).
- Text, report and figures: Creative Commons Attribution 4.0 (CC BY 4.0).
- Data: terms of each provider. Embassy PM2.5: AirNow programme (US EPA, US Department of State), via OpenAQ and the
  AirNow archive; preliminary data, not verified by the EPA. NOAA ISD: public domain. METAR: Iowa Environmental
  Mesonet. Official 2021 file (`donnees/brut/NDjamena_PM2.5_2021_YTD.csv`): Yarber (2025), https://doi.org/10.5281/zenodo.16455539, CC BY 4.0.
  CAMS EAC4 and ERA5: contain modified Copernicus Atmosphere Monitoring Service and Copernicus Climate Change
  Service information (2026). MODIS: NASA GIBS. SEVIRI: © EUMETSAT (EUMETView). SoilGrids: ISRIC, CC BY 4.0.

## Citation

Mahamat Ali Ousmane (2026). *Desert dust in N'Djamena (Chad) PM2.5: observations and WRF-Chem* (version 2.0.0).
Zenodo. https://doi.org/10.5281/zenodo.25018306 — see also `CITATION.cff`.

Author: Mahamat Ali Ousmane — ORCID [0009-0009-6013-2834](https://orcid.org/0009-0009-6013-2834) — contact:
mahamatmoud@gmail.com
