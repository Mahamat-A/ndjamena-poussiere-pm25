# Desert dust in N'Djamena (Chad) PM2.5: what the observations say, and why a regional model cannot yet quantify it

*Mahamat Ali Ousmane — version 1.0.0, December 2026.*

---

## Summary

PM2.5 in N'Djamena is very high: **90 µg/m³ on average and 131 µg/m³ in the dry season** (November–April) at the US Embassy monitor (2020–2025); the mean is about 18 times the WHO annual guideline (5 µg/m³). Two sources mix: **desert dust** (Sahara, Bodélé Depression) and **local non-desert pollution** (combustion, dust raised in the city).

**Main result, from observations alone** (embassy PM2.5 + airport weather observations): in the dry season (November–March, 649 days), desert dust makes up **between 39 % and 67 %** of measured PM2.5. The lower bound counts as desert dust only the excess on days when the station reports dust or a visibility ≤ 5 km; the upper bound counts as desert dust everything above a local floor derived from clear days. The share varies strongly from month to month (lower bound: 7 % in November, 53 % in February).

**Modelling.** We tried to refine this split with WRF-Chem (27 and 9 km, AFWA dust emission, ERA5 meteorology), evaluated against nine criteria fixed before the results. The work found and corrected several input and method errors, and showed two points useful to any user of this configuration: (1) with the global clay map shipped with WRF, the clay dependence of AFWA emission makes a sand sea (the Djourab) emit 3 to 5 times more than the Bodélé Depression per unit area (6 to 9 times more in total), contrary to observations; we removed this dependence; (2) comparing the model's dust PM2.5 (geometric cut-off) with a BAM-1020 (aerodynamic cut-off) overestimates the desert share by a factor of about 1.3 to 2.2.

After the corrections, **the model reproduces the observed mean, but through compensating errors**: it misses almost all the dust of hazy days (regional background) and exaggerates the episodes, especially at night. A test that nudges the model winds towards ERA5 changes nothing: **meteorology is not the cause**. Diagnostics with CAMS and back-trajectories point to dust arriving from the east (domain boundaries without dust, eastern Chad sources switched off by our source map) and to the behaviour of the near-surface air layer at night. **We therefore give no model-based split**: the observed range is the result, and we state precisely what would need to be corrected.

---

## 1. Context and objective
N'Djamena has heavy particulate pollution in the dry season, from two origins:
- **desert dust**, from the Sahara and mainly from the Bodélé Depression, about 600 km to the north-east;
- **non-desert** sources: combustion (wood and charcoal, waste, generators, traffic) and local dust raised by human activity (many roads are unpaved).

**N'Djamena in brief.** Capital of Chad, in the heart of the Sahel (12.1° N; 15.0° E; 295 m above sea level), on the east bank of the Chari river at its confluence with the Logone, facing Kousséri (Cameroon). About 1.5 million inhabitants (estimates of 1.4 to 1.7 million in 2024; about 950,000 at the 2009 census), growing fast. Hot semi-arid climate: about 450 to 500 mm of rain per year, almost all between June and September (maximum in August). From November to March there is no rain and the prevailing wind blows from the north (39 to 58 % of observations depending on the month): this is the Harmattan, which crosses the desert and the Bodélé Depression, about 600 km to the north-east, often described as the most active dust source in the world. During the monsoon the wind blows from the south and south-west. Mean daily maximum temperatures range from 33 °C in January to 42 °C in April (airport observations, 2020–2025). Lake Chad lies about a hundred kilometres to the north-west.

![Location](../figures/fig_situation.png)
**Figure 1.** a) Location of N'Djamena, the Bodélé Depression and the model domains (terrain above 1,000 m in grey). b) Monthly mean PM2.5 at the US Embassy, 2020–2025 (orange: dry season, November–April).


**Objective:** estimate the share of each in measured PM2.5, first from observations, then with a regional model checked against independent observations.

To our knowledge, the only published evaluation of a chemistry-transport model against the N'Djamena monitor is Yarber & Jenkins (2026). With WRF-Chem/GOCART at 20 km, they find a mean daily bias of **+86 µg/m³** in the dry season (correlation 0.63), attributed mainly to excess dust; they recommend a better dust treatment, finer resolution, regional inventories and nudging of the meteorology towards an analysis. We found no published desert / non-desert split for N'Djamena. For comparison, in Bamako crustal dust makes up 24 % of PM2.5 in January 2009 (Doumbia et al., 2023, filters and PMF analysis, traffic site).

## 2. Data

### 2.1 US Embassy PM2.5
- **Instrument:** BAM-1020, AirNow programme. It is **the only ground PM2.5 measurement in N'Djamena.**
- **Series:** merge of OpenAQ (location 8553) and the public AirNow archive, which fills part of the gaps. Time offsets corrected (AirNow hours are hour-beginning and shifted during US daylight saving time).
- **Quality control:** saturations, stuck values, isolated spikes and values flagged invalid are identified. For 2021, the series is identical to the reference published by Yarber (Zenodo 10.5281/zenodo.16455539).
- **Coverage:** 02/08/2020 to 25/03/2025, **85.5 % of hours valid** (34,797 of 40,685), **1,435 days** with at least 18 valid hours. Real outage from 12/04 to 09/08/2023.

### 2.2 Surface weather observations
- **NOAA ISD** (synoptic and METAR reports): wind, visibility, present weather, temperature and dew point. N'Djamena (375 to 742 observations per 14-day window), Faya-Largeau (daytime only) and other stations in Chad and Niger (15 in total) for evaluating the model meteorology. METARs from the Iowa Environmental Mesonet as a complement for N'Djamena.

### 2.3 Satellites
- **MODIS Deep Blue** (Terra ~09:30, Aqua ~12:30 UTC): aerosol optical depth (AOD) at 550 nm, whole column, all aerosols, daytime and clear sky. Read from NASA GIBS images by decoding the colour palette. A decoding error for the "< 0" class was corrected on 05/12/2026 (effect limited to the south of the domain).
- **SEVIRI Dust RGB** (Meteosat, EUMETView): infrared signature of **dense dust**, day and night. Colour classification calibrated on 5 images. **It does not see a thin haze.**

### 2.4 CAMS (EAC4 reanalysis, 3-hourly)
PM2.5, total AOD and dust AOD, at the N'Djamena point and over the domain. **It is a model** (with assimilation of MODIS AOD), used as a point of comparison, never as the truth.

### 2.5 What each observation measures
| Source | Measures | Cannot, on its own, tell |
|---|---|---|
| Embassy | surface PM2.5, all origins | the origin of the particles |
| MODIS | optical properties of the column, all aerosols, daytime, clear sky | emission, altitude, aerosol type |
| SEVIRI | presence of **dense** dust | emission; a thin haze |
| Visibility, present weather | transparency of near-surface air; dust reported by the observer | the column; a mixture of causes |

**None of them measures emissions.** They tell **where and when** there is aerosol, not **why**.

## 3. What the observations say

### 3.1 Levels, seasons, diurnal cycle (embassy)
- **Mean:** 90 µg/m³ over valid hours; hourly median 50.
- **Seasons:** **131 µg/m³ in the dry season** (November–April), **26 in the rainy season** (June–September); maximum in February–March (155–157).
- **Standards:** 95 % of days exceed the WHO daily guideline (15 µg/m³), 66 % exceed 45.
- **Diurnal cycle** (medians, local time): two peaks, at 08:00 (82) and 20:00 (109), and a minimum in the afternoon (34–37 between 13:00 and 16:00): the signature of local emissions trapped in a shallow air layer in the morning and evening.

### 3.2 CAMS against the measurements
- Over 11,604 common hours, **CAMS underestimates by 41 %** (54 vs 92 µg/m³). Correlation 0.54 hourly and 0.74 daily: CAMS follows the **dust episodes** well.
- On days when dust makes up less than half of the CAMS AOD (373 days), the correlation drops to 0.36: **the non-desert part is poorly represented** in CAMS.

### 3.3 The Bodélé → N'Djamena gradient (10 windows of 14 days, 2020–2025)
For each dry season, one "clean" window (little dust) and one "dust" window (storms) were chosen from the frequency of dust reported at the airport.
- **MODIS:** AOD falls by a factor of 6 to 14 between Bodélé and N'Djamena in clean windows, by 2.7 to 3.5 in dust windows (except 2022-23 and 2023-24). In the clean season it drops to a background of about 0.2 within 150 to 200 km. The plume stretches to the west-south-west; **N'Djamena lies on the edge of its axis.**
- **SEVIRI** (window 5, hourly): dense dust 7 % of the time over Bodélé, 1 % over N'Djamena.
- **Visibility ≤ 5 km in N'Djamena:** 1 to 14 % of observations in clean windows, 46 to 58 % in dust windows (except one: 16 %).

**Reading:** Bodélé is a concentrated source; dense dust rarely reaches N'Djamena in clean windows, but really arrives during storms.

![Observed Bodélé → N'Djamena gradient (observations only). a)](../figures/fig_gradient_observe.png)
**Figure 2.** Observed Bodélé → N'Djamena gradient (observations only). a) Decrease of MODIS AOD from Bodélé to three arrival areas, for the 10 windows; b) mean MODIS AOD profiles along the three axes; c) diurnal cycle of the observed 10 m wind at Faya-Largeau and N'Djamena (NOAA ISD).

## 4. Desert share estimated from observations alone (main result)

### 4.1 Method (rules fixed before the calculation)
Data: embassy PM2.5 + airport METAR/ISD, November–March 2020-21 to 2024-25, **649 valid days**.
- **Dust day:** present-weather code for dust (the station uses 06, "widespread dust in suspension") or visibility ≤ 5 km.
- **Clear day:** no dust or haze code and visibility ≥ 10 km all day (only 29 days, as visibility is often capped at 8–10 km; variant with ≥ 8 km: 73 days, almost identical results).
- **Lower bound:** the local level is the median of nearby clear days (± 15 days, otherwise the monthly median); only the part above this level, **on dust days only**, is counted as desert dust. Any dust on other days is counted as local → lower bound.
- **Upper bound:** the diurnal variation of clear days above the daily low level (10th hourly percentile) is at least local; from it a monthly local floor is derived (38 to 59 µg/m³ depending on month and variant); **everything else** in each day's PM2.5 is counted as desert dust → upper bound.
- **Check of the assumption "the local level does not change on dust days":** the evening peak (19–21 h minus 14–16 h), the signature of local combustion, is 94 µg/m³ on clear days and 93 on dust days.

![a) How the lower bound is built, example of the 2021-22 seas](../figures/fig_part_desertique_observee.png)
**Figure 3.** a) How the lower bound is built, example of the 2021-22 season: daily measured PM2.5, local level from clear days, and desert dust counted on dust days only. b) Lower bound by window against the WRF v2 model (before correction).

### 4.2 Results
- **Dry season: 39 % to 67 %** (upper bound across 4 variants: 62 to 67 %).
- Lower bound **by month**: November 7 %, December 29 %, January 46 %, February 53 %, March 42 %; **by season**: from 27 % (2024-25) to 47 % (2021-22).
- **By window** (then used to judge the model):

| Window | Period | Observed desert share |
|---|---|---|
| F1 clean 2020-21 | 06–19/01/2021 | 30 – 55 % |
| F2 dust 2020-21 | 18–31/03/2021 | 55 – 80 % |
| F3 clean 2021-22 | 19/12/2021 – 01/01/2022 | 25 – 54 % |
| F5 clean 2022-23 | 09–22/12/2022 | 19 – 57 % |

![Desert share of PM2.5: observed range without model (grey) f](../figures/fig_fourchette_finale.png)
**Figure 4.** Desert share of PM2.5: observed range without model (grey) for the whole dry season and for each window, against WRF-Chem before correction (v2), corrected (v3) and corrected with winds nudged towards ERA5. For the model, the dot is the central value and the bar spans the low to high aerodynamic cut-off.

**What the range does not say:** it relies on a single station, on visibility observations that are often capped, and on the assumption of a local level that is stable from day to day. The "dust" counted here is everything that comes with a reported dust day: it may include local dust raised by the same wind. It is a wide range, but obtained without any model.

## 5. Modelling

### 5.1 Final configuration (v3)
| Element | Choice |
|---|---|
| Model | WRF-Chem 4.7.1, with one modified line (see 5.2, item 4) |
| Meteorology | ERA5 (Copernicus), initial and boundary conditions; no nudging (nudging was tested, see 6.4) |
| Domains | 27 km (3.6–24.9 N; 3.8–28.2 E) and 9 km (9.9–17.8 N; 11.9–20.1 E) |
| Boundary layer / land surface | MYNN / Noah |
| Dust | AFWA (`dust_opt=3`) **without clay dependence** (near-constant efficiency β, see 5.2); vegetation mask (`dust_veg=1`) |
| Source map | Ginoux erodibility (EROD) × weights derived from SEVIRI (see 5.3) |
| Chemistry | `chem_opt=300` (simple GOCART), dust only (no anthropogenic emissions), passive tracer |
| Deposition | dry deposition and settling; no wet scavenging (dry season) |
| Aerosol radiative effect | no (`aer_ra_feedback=0`) |
| Chemical boundary conditions | **zero** (no dust enters) |
| Emission strength | `dust_alpha` rescaled on regional MODIS AOD (see 5.4) |
| Model dust PM2.5 | **aerodynamic cut-off**: 0.72 × size bin 1 (bounds 0.57 and 0.97) (see 5.2, item 6) |

### 5.2 Errors found and corrected along the way
The set-up was developed on several windows. The following errors and shortcomings were found, understood and corrected (items 4 and 5 are modelling choices); runs made before each correction were discarded or recomputed.
1. **No dry deposition of dust** with `chem_opt=401`: the code forbids it (`numgas = 0`). → `chem_opt=300`.
2. **Clay and sand set to zero** in the input files (01/12/2026). → inputs rebuilt; since then, **the values** of each input and the functioning of **each process** are checked within the first 6 hours of every run.
3. **Negative initial soil moisture** in some layers (minimum −0.006): Noah makes them wet within three days and 1 to 12 % of the desert stops emitting. → layers ≤ 0 replaced by the smallest positive value of the same grid cell.
4. **Clay was driving the source map (a modelling choice, not a code error).** In AFWA, the sandblasting efficiency β follows the Marticorena & Bergametti (1995) relation: β = 10^(13.6 × clay − 6), clay being a mass fraction capped at 0.20 (same form in other models, e.g. CTSM: 13.4). With the clay map shipped with WRF (FAO, 0–30 cm, in large blocks, unreliable over the Sahara), β was 15 to 40 times larger over the Djourab sand sea (21 % clay) than over Bodélé (8 %), and the Djourab emitted 3 to 5 times more per unit area (6 to 9 times more in total), contrary to MODIS and SEVIRI; 73 to 79 % of the domain emission came from cells at the cap. A second global map (SoilGrids 2.0) gives very different values (Bodélé 20 %, Djourab 18 %): the input is uncertain by a factor of 2 to 3, which changes β by a factor of 10 or more. **We therefore removed the clay dependence**, using the form written in the scheme's description paper (LeGrand et al., 2019, GMD 12, 131: β = 10^(0.134 × clay − 6), clay as a fraction), which makes β almost constant (1.00 to 1.06·10⁻⁶). *Note:* the text of that paper and the code differ by a factor of 100 in the coefficient; the code follows the usual form (same coefficient as CTSM, i.e. 0.134 × clay in percent), and the paper itself notes that its form "may underrepresent" the soil effect. Our choice therefore amounts to **deliberately removing the clay effect**, not to fixing the code. → one modified line (`module_gocart_dust_afwa.F`, l. 595) in a separate copy of WRF-Chem.
5. **Source map.** Even without clay, the EROD erodibility (Ginoux, topographic) does not distinguish Bodélé from a band of soils on the path to N'Djamena (0.84 vs 0.76), whereas SEVIRI sees 7 to 40 times less dense dust there in the clean season. → SEVIRI weights (5.3).
6. **Definition of dust PM2.5.** The model cuts at 2.5 µm **geometric** diameter; the BAM-1020 cuts at 2.5 µm **aerodynamic** diameter, i.e. about 1.6–1.9 µm geometric for dust of density 2.5 g/cm³. → only size bin 1 counts, and only partly (0.57 to 0.97 depending on the size distribution within the bin; central value 0.72 with the Kok, 2011, distribution). The old definition overestimated dust PM2.5 by a factor of 1.3 to 2.2; **the "surface excess" we thought we saw in the clean season was largely this artefact.**

![Clay driving AFWA emission (item 4): a) clay of the WRF inpu](../figures/fig_diag_argile.png)
**Figure 5.** Clay driving AFWA emission (item 4): a) clay of the WRF input map (FAO); b) SoilGrids 2.0 clay on the WRF grid; c) β as a function of clay with the code formula, for each region with both maps.

![Effect of the PM2.5 definition (item 6, configuration v2): a](../figures/fig_pm25_aerodynamique.png)
**Figure 6.** Effect of the PM2.5 definition (item 6, configuration v2): a) ratio of WRF dust PM2.5 to measured PM2.5 with the old geometric cut-off and the aerodynamic cut-off (low, central, high); b) F3 day by day.

### 5.3 Source map derived from SEVIRI
- Frequency of dense dust in SEVIRI, **09 UTC images only**, over 437 dry-season days **outside** all simulated windows; terrain > 800 m excluded; 0.25° smoothing. Weight = frequency / Bodélé median, bounded between 0.05 and 1; EROD × weight.
- **History of the rule, written as it happened:** a first rule, fixed in advance (all hours, normalised by the 95th percentile), failed its own check (the band weighed as much as Bodélé, because SEVIRI also sees transported dust). The "09 UTC" rule was chosen **after** seeing the frequencies by hour, but before any simulation and without looking at N'Djamena; it relies on the fact that Bodélé emission follows the morning breakdown of the nocturnal low-level jet (Washington & Todd, 2005): over North Africa, 65 % of the dust source activations seen by SEVIRI occur between 06 and 09 UTC (Schepanski et al., 2009). It passed two tests fixed in advance: stability between two groups of years (weights within a factor of 2) and no false signal on weak-wind days at Faya.
- Median weights: Bodélé 1.00; band on the path 0.35; Kanem 0.13; Djourab 0.05.
- **Consequence:** SEVIRI is no longer a fully independent data set for judging the model's source distribution.

![Dust source map: a) Ginoux erodibility (EROD); b) SEVIRI 09 ](../figures/fig_carte_seviri_B.png)
**Figure 7.** Dust source map: a) Ginoux erodibility (EROD); b) SEVIRI 09 UTC weight; c) map used in v3 (EROD × weight). Nothing is coloured below 0.1.

### 5.4 Rescaling of the emission strength
Since dust is a passive tracer without feedback, concentrations are proportional to `dust_alpha`. Rule fixed in advance: factor c = MODIS AOD / model dust AOD over the region 13–20 N, 10–24 E, **N'Djamena excluded** (± 1.5°), at the same overpasses, on F2. Result: **c = 0.651** (38,379 pixels), `dust_alpha` = 239.8. Check with CAMS over the same region: **c = 0.373**. MODIS and CAMS differ by a factor of 1.75: **the absolute level of the model dust is uncertain by at least this factor.**

### 5.5 Evaluation: nine criteria fixed before the results
1. active processes (deposition, emission);
2. Bodélé / Kanem AOD contrast within a factor of 2 of MODIS;
3. Bodélé → N'Djamena AOD decrease at least half that of MODIS;
4. column over N'Djamena between 0.5 and 2 times MODIS;
5. dust PM2.5 ≤ total measured PM2.5;
6. daily correlation ≥ 0.6 and no afternoon excess;
7. 10 m wind bias < 1 m/s;
8. **no compensation** (added on 08/12): criteria 5 and 4 checked separately on background days and episode days;
9. **the model desert share overlaps the observed range** (section 4) (adopted on 08/12).

**No split is given if a criterion fails.** For each diagnostic test, the prediction and the decision rule were written before the calculation (script headers).

*Note: in the processing chain, criteria 5 and 8 still use the old geometric definition; corrected numbers are given below.*

## 6. Model results

### 6.1 Before removing clay and introducing the new map (configuration v2, windows F1, F2, F3, F5)
| Window | Observed | Model (aerodynamic cut-off, low–central–high) | Criterion 9 |
|---|---|---|---|
| F1 clean 2020-21 | 30–55 % | 37 / 46 / 62 % | overlaps |
| F2 dust 2020-21 | 55–80 % | 38 / 48 / 65 % | overlaps at one edge |
| F3 clean 2021-22 | 25–54 % | 75 / 94 / 127 % | **above** |
| F5 clean 2022-23 | 19–57 % | 35 / 44 / 59 % | overlaps |

Even when the mean overlaps, the sources are misplaced (the Djourab emitting 6 to 9 times more than Bodélé in total; column over N'Djamena ×2 to ×4 compared with MODIS and CAMS in the clean season) and criterion 8 fails in all four windows. These results led us to stop the rerun of the 10 windows on 07/12 and to look for the cause (5.2, items 3 to 6).

### 6.2 Corrected configuration v3, window F2 (18–31/03/2021)
Without clay dependence, with the SEVIRI map, corrected soil moisture and the rescaling:
- **Mean:** 146 µg/m³ of dust PM2.5 against 244 µg/m³ total measured, i.e. **60 %** (low–high: 47–81 %): **within the observed range (55–80 %)**. Criterion 9 passed.
- **But through compensation:**
  - **hazy days (18–23/03)**: 3 to 18 µg/m³ in the model, against 0–139 µg/m³ of observed dust (mean of the bounds 22–85);
  - **episodes (24–30/03)**: up to 378 µg/m³ per day (26/03, observed 166–200), with **night peaks of 820 to 1,340 µg/m³** of dust alone, often above the total PM2.5 measured at the same hour (up to 1.9 times on 26/03);
  - **onset of the 24/03 episode: 17 h late**;
  - 6 days out of 12 within the observed range; daily correlation 0.64 (0.82 before the correction).
- Criterion 8: **fails** (background too low).

![Window F2 (March 2021) at N'Djamena: hourly measured PM2.5 (](../figures/fig_f2_v3_complet.png)
**Figure 8.** Window F2 (March 2021) at N'Djamena: hourly measured PM2.5 (BAM) against WRF dust PM2.5 before correction (v2) and corrected (v3, final α); bottom: daily ratio to measured PM2.5, with the observed range for the whole window.

**Removing clay and the new map improved the source distribution (per unit area, Bodélé now emits more than the Djourab and twice as much as the band on the path, as MODIS and SEVIRI require), but not the series at N'Djamena.** A rescaling, which multiplies everything by the same factor, cannot correct this shape.

### 6.3 Model meteorology (no new run)
- **Against ERA5, same grid:** the low-level jet over Bodélé is too weak (925 hPa: −2.0 m/s in F2, −3.9 m/s in F3); the vector wind difference at 925 hPa over the source area and the path grows from about 3 m/s at the start to **5–7 m/s from the 2nd day** (circulation drift).
- **Against 15 stations (9 to 13 per window):** median 10 m wind bias from −0.2 to +0.9 m/s; the model has almost no calm winds (0–2 % of hours vs 2–11 %); nights 2 to 4 °C too cold, air too dry. At Faya, the model wind is stronger than at the station, **but so is ERA5**: the difference partly comes from the station (oasis, point vs 27 km grid cell).

![Model meteorology against ERA5: mean WRF − ERA5 wind speed d](../figures/fig_eval_meteo_era5.png)
**Figure 9.** Model meteorology against ERA5: mean WRF − ERA5 wind speed difference at 925 hPa for F2 and F3, and growth of the vector wind difference over the source area and the path with simulation day.

![Model meteorology against the stations: mean 10 m wind (one ](../figures/fig_eval_meteo_stations.png)
**Figure 10.** Model meteorology against the stations: mean 10 m wind (one point per station and window), and wind and 2 m temperature biases by station latitude, day and night.

### 6.4 Test: winds nudged towards ERA5 (rule written before the calculation)
Only difference from v3: nudging of the wind (u, v) towards ERA5 above the boundary layer, on both domains. Rule: success if the compensation disappears, the onset of 24/03 is within 6 h and the daily correlation reaches 0.7.

| Measure | Without nudging | With nudging |
|---|---|---|
| Vector difference from ERA5, 925 hPa (m/s) | 5.5 | 3.0 |
| Days within the observed range | 6 / 12 | 5 / 12 |
| Daily correlation with the middle of the range | 0.70 | 0.69 |
| Background days (observed 22–85 µg/m³) | 13 | 19 |
| Episode days (observed 217–263 µg/m³) | 227 | 191 |
| Delay of the 24/03 onset | 17 h | 19 h |

**Verdict: failure.** The nudging works (the difference from the ERA5 wind is almost halved), but the hourly series remain almost identical. **The circulation drift does not explain the discrepancies.**

![Test of winds nudged towards ERA5 on F2: hourly series (top)](../figures/fig_bilan_nudging.png)
**Figure 11.** Test of winds nudged towards ERA5 on F2: hourly series (top) and daily means against the observed desert range (bottom), with and without nudging.

*Method note: a dry run on the partial outputs revealed, before the result, that the model daily means were taken over 24 h whereas the observed range only counts measured hours. Both simulations are now averaged over measured hours; this makes the version without nudging less favourable (background days: 37 → 13 µg/m³).*

### 6.5 Where the missing dust might come from (no new run)
- **CAMS sees the background that the model lacks.** Hazy days: dust AOD over N'Djamena 0.32 in CAMS against 0.09 in the model. Episode days: 0.72 against 2.13 (model ×3).
- **Back-trajectories with the ERA5 wind (925 hPa):** the air of hazy days comes from the **east and north-east** (Sudan, southern Libya, eastern Chad); 40 trajectories out of 48 leave the domain within about 3 days, mostly through the eastern boundary, where CAMS has a dust AOD of 0.19.
- **Maps:** the model concentrates its dust in the Bodélé → Lake Chad plume, which passes west of N'Djamena, and leaves eastern Chad clean; CAMS has 0.2 to 0.3 everywhere there.
- **24/03 episode:** CAMS raises the dust within a few hours (06–09 UTC; BAM: 03–06 UTC); the model is 19 h late even with the ERA5 wind. The air again comes from the east, with little dust at the boundary (0.1–0.3): **the dust at the onset of the episode would be raised along the way**, in eastern Chad, where our map has no active source. *A consistent hypothesis, not demonstrated.*
- **Order of magnitude:** about half of the missing background could enter through the eastern boundary; the rest would come from sources along the path. Over the whole of F2, the dust that should enter through the boundaries amounts to about 11 % of the model emission (5 % in the clean season).

![Hazy days of F2 (18–23/03): mean dust AOD in CAMS and in WRF](../figures/fig_diag_brume_bords.png)
**Figure 12.** Hazy days of F2 (18–23/03): mean dust AOD in CAMS and in WRF v3, ERA5 back-trajectories from N'Djamena, day-by-day comparison at N'Djamena, and share of air that came from outside the model domain.

## 7. What can be concluded
1. **The desert share of N'Djamena PM2.5 in the dry season lies between 39 and 67 %**, from observations alone, with strong monthly variation. This is our result.
2. **The model does not allow this split to be refined.** It reproduces the mean of the corrected window (60 %), but by compensating a missing background with episodes that are too strong. Giving its number would be giving a right answer for the wrong reasons.
3. **Causes identified and ruled out:**
   - identified and corrected: source distribution driven by an unreliable clay map (dependence removed), erodibility map that does not distinguish the real sources (SEVIRI weights), negative soil moisture, PM2.5 definition;
   - ruled out by a test: circulation drift (nudging towards ERA5 without effect), plume position for hazy days (nothing within 150 km), deposition and settling (consistent with the physics), optics (mass extinction efficiency 0.61–0.74 m²/g);
   - remaining, quantified but not corrected: **no dust at the boundaries**, **eastern Chad sources switched off by the map**, **night peaks** (near-surface air layer), **absolute level uncertain by a factor of 1.75** (MODIS vs CAMS).

## 8. Limitations
- **A single ground PM2.5 station**, and a single window computed with the final configuration (F2): windows F1, F3 and F5 were not rerun with v3.
- **Windows chosen at the extremes** of dust frequency: regression to the mean makes a model look too high in "clean" windows and too low in "dust" windows. Window results do not generalise to the whole season.
- **Wide observed range** (39–67 %), derived from often-capped visibilities and an assumption of a stable local level.
- **MODIS unreliable over N'Djamena in the clean season** (AOD 0.09–0.19, close to the Deep Blue uncertainty; correlation with the BAM at overpasses −0.10 to +0.07), and doubtful over bright surfaces such as Bodélé.
- **Source map derived from SEVIRI:** SEVIRI is no longer independent for judging the distribution; weight of the band known within a factor of 2; "09 UTC" rule chosen after seeing the frequencies by hour (stated in 5.3).
- **No chemical boundary conditions**, no dust radiative effect, no anthropogenic emissions in the model.
- **Absolute level** rescaled on MODIS, uncertain by a factor of 1.75 (CAMS).
- **Local dust raised by human activity**: represented in no model.
- Criteria 5 and 8 of the processing chain still use the geometric PM2.5 definition (corrected numbers given separately).

## 9. What should be done next (not done)
1. **Boundary conditions from CAMS** (3-D dust, conversion of its 3 size bins to the 5 GOCART bins).
2. **Source map extended to eastern Chad** (Ouaddaï, Batha, Ennedi), for example from SEVIRI frequencies at several hours or from a published source map.
3. **Nocturnal boundary layer:** compare with profiles (radiosondes, CALIPSO) and test another boundary-layer scheme on the night peaks.
4. **A second PM2.5 measurement** in N'Djamena (low-cost sensors calibrated against the BAM), and chemically analysed filters to separate crustal and combustion sources, as in Bamako.
5. Report to the authors of the AFWA scheme the factor-100 difference between the text of LeGrand et al. (2019) and the code for β, and test a regional clay map rather than removing the clay effect.

## 10. Data, code and reproducibility
- Scripts: `scripts/` (chain `enchainer_v3.py`, criteria, diagnostics, figures); Python 3.12 (numpy, pandas, scipy, netCDF4, matplotlib, rasterio, cartopy).
- WRF-Chem 4.7.1 and the modified line: `wrf/README_BETA.txt`.
- The model outputs (several tens of GB) are not deposited; the series and tables used in the text are (`synthese/`).
- Public data: AirNow / OpenAQ (embassy), NOAA ISD, Iowa Environmental Mesonet, NASA GIBS (MODIS), EUMETView (SEVIRI), Copernicus (ERA5, CAMS EAC4), SoilGrids (ISRIC).

---
**References:** Yarber & Jenkins 2026 (JGR Atmospheres, doi:10.1029/2025JD045007); LeGrand et al. 2019 (GMD 12, 131); Marticorena & Bergametti 1995 (JGR 100, 16415); CTSM code `DustEmisZender2003.F90` (github.com/ESCOMP/CTSM); Doumbia et al. 2023 (Atmosphere 14, 684); Ginoux et al. 2001 (JGR 106, 20255); Kok 2011 (PNAS 108, 1016); Washington & Todd 2005 (GRL 32, L17701); Schepanski et al. 2009 (JGR 114, D10201).
