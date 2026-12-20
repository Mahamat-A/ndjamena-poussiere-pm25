# Desert dust in N'Djamena (Chad) PM2.5: observations and WRF-Chem

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25018306.svg)](https://doi.org/10.5281/zenodo.25018306)

**Question.** What share of the PM2.5 measured in N'Djamena in the dry season comes from desert dust (Sahara, Bodélé
Depression), and what share from local pollution (combustion, dust raised in the city)?

**Report:** [`report/report.md`](report/report.md).

> **Corrections (December 2026):** the observed desert share is **46–71 %**, not 39–67 %, and the March 2021 model share is 86 %, not 60 %.
> Version 1.0.2 also corrects the clock of part of the hourly data and keeps the storm hours at the monitor ceiling (mean PM2.5: 93 µg/m³, 136 in the dry season).
> See [`ERRATA.md`](ERRATA.md). The text of the report is unchanged.

## Main results

- **From observations alone** (US Embassy PM2.5 + airport weather observations, November–March 2020–2025, 649 days):
  desert dust makes up **between 39 % and 67 %** of PM2.5 in the dry season. The share varies strongly from month to
  month (lower bound: 7 % in November, 53 % in February).
- **WRF-Chem** (27/9 km, ERA5, AFWA dust emission) reproduces the mean of a March 2021 window (60 % against 55–80 %
  observed), but **through compensating errors**: it misses almost all the dust of hazy days and exaggerates the
  episodes, especially at night. The model is therefore not used to refine the split.
- **What was corrected:** source distribution driven by an unreliable clay map (the Djourab sand sea emitted 3 to 5
  times more than Bodélé per unit area), erodibility that does not distinguish the real sources (replaced by weights
  derived from SEVIRI), negative initial soil moisture, and the PM2.5 definition (geometric cut-off in the model vs
  aerodynamic cut-off of the BAM-1020, which overestimated the desert share by a factor of 1.3 to 2.2).
- **What was ruled out by a test:** circulation drift (winds nudged towards ERA5 change nothing), plume position for
  hazy days, deposition, optics.
- **What remains:** no dust at the domain boundaries, missing sources in eastern Chad, night peaks, absolute level
  uncertain by a factor of 1.75 (MODIS vs CAMS), a single measurement station.

![Desert share: observations vs model](figures/fig_fourchette_finale.png)

## Contents

| Folder | Content |
|---|---|
| `report/` | report (`report.md`) |
| `figures/` | figures cited in the report |
| `synthese/` | numerical results (`.txt`, `.csv`, `.md`) written by the scripts; `fiches/`: criteria of each simulation |
| `scripts/` | Python and shell scripts: data, WRF-Chem chain, criteria, diagnostics, figures; `mesures/`: embassy series and CAMS |
| `donnees/` | embassy PM2.5 series (`ambassade_pm25_finale.csv`), airport METAR, NOAA ISD extracts, CAMS EAC4 (N'Djamena point and domain), window dates |
| `wrf/` | namelists of the final simulation (with and without winds nudged towards ERA5) and the modified line of WRF-Chem (`beta_sans_argile.patch`, `README_BETA.txt`) |

**Language.** The report, this README, the figures and the citation file are in English. Folder and file names, code
comments and the raw result files written by the scripts (`synthese/`) are in French: `donnees` = data,
`synthese` = results, `fenêtre` = window, `poussière` = dust, `borne basse / haute` = lower / upper bound.

The WRF-Chem outputs (several tens of GB per window), the ERA5 files, the SEVIRI and MODIS images and the DACCIWA2
inventory are not deposited; the scripts that produce or download them are.

## Reproducing

Python 3.12 (numpy, pandas, scipy, netCDF4, matplotlib, rasterio); WRF 4.7.1 / WRF-Chem 4.7.1 and WPS. The scripts
expect the original working layout (`donnees/`, `synthese/`, `runs_v2/`, `runs_v3/`, `tests/` at the same level as
`scripts/`).

1. **Measurements:** `scripts/mesures/fusion_airnow.py`, `fusion_finale.py` (embassy series), `analyse_finale.py`,
   `comparer_cams.py`; METAR and ISD: `metar_wrf.py`.
2. **Observed desert share:** `part_desertique_observee.py` (lower bound), `borne_haute_observee.py` (upper bound).
3. **Satellite observations:** `modis_gibs.py`, `gradient_observe.py`, `seviri_frequence.py`.
4. **SEVIRI source map:** `seviri_carte_telecharger.py`, `construire_carte_seviri_B.py`,
   `controle_carte_hors_ligne.py`, `appliquer_erod_seviri.py`.
5. **Simulations:** `era5_fenetres.py` (Copernicus key in `~/.cdsapirc`), `enchainer_v3.py` (WPS, real, input
   corrections, WRF-Chem, criteria), `calage_alpha.py` (rescaling on MODIS), `enchainer_nudging.py` (winds nudged
   towards ERA5).
6. **Evaluation and diagnostics:** `batterie_evaluation.py`, `critere_periodes.py`, `critere_fourchette.py`,
   `pm25_aerodynamique.py`, `eval_meteo_era5.py`, `eval_meteo_stations.py`, `bilan_nudging.py`, `diag_*.py`.
7. **Figures:** `figure_fourchette_finale.py` (main figure), `figure_f2_v3.py` (F2 series), `figure_carte_sources.py`
   (source map), `figure_situation.py` (location map and monthly PM2.5).

The rules of each test were written before the calculation; they are in the header of the corresponding script.

## Licences

- Code (`scripts/`, `wrf/beta_sans_argile.patch`): MIT licence (`LICENSE`).
- Text, report and figures: Creative Commons Attribution 4.0 (CC BY 4.0).
- Data: terms of each provider. Embassy PM2.5: AirNow programme (US EPA, US Department of State), via OpenAQ and the
  AirNow archive; preliminary data, not verified by the EPA. NOAA ISD: public domain. METAR: Iowa Environmental
  Mesonet. CAMS EAC4 and ERA5: contain modified Copernicus Atmosphere Monitoring Service and Copernicus Climate Change
  Service information (2026). MODIS: NASA GIBS. SEVIRI: © EUMETSAT (EUMETView). SoilGrids: ISRIC, CC BY 4.0.

## Citation

Mahamat Ali Ousmane (2026). *Desert dust in N'Djamena (Chad) PM2.5: observations and WRF-Chem* (version 1.0.0).
Zenodo. https://doi.org/10.5281/zenodo.25018307 (all versions: https://doi.org/10.5281/zenodo.25018306) — see also
`CITATION.cff`.

Author: Mahamat Ali Ousmane — ORCID [0009-0009-6013-2834](https://orcid.org/0009-0009-6013-2834) — contact:
mahamatmoud@gmail.com
