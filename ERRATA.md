# Errata to report v1.0.0 (December 2026; Sections 1–3: version 1.0.1; Sections 4 (updated) and 5: version 1.0.2)

Follow-up work on a dust emission scheme for Bodélé ([doi:10.5281/zenodo.25277627](https://doi.org/10.5281/zenodo.25277627),
repository `bodele-dust-scheme`) revealed errors in
report v1.0.0 ([`report/report.md`](report/report.md)). The text of v1.0.0 is left unchanged; this file lists the corrections.

## 1. Observed desert share (main result)

**Error.** To identify clear days, the processing read the airport reports. When a SYNOP and a METAR report had the same time,
it kept the SYNOP, which often codes a visibility of 10 km by default, instead of the METAR, which gives the real visibility
(often 6 to 8 km). Hazy days were therefore counted as clear, and the local pollution level was taken from the wrong days.

**Correction.** Visibility is read from the METAR reports only. The visibility threshold for a clear day (6 km) is the highest one
that leaves at least three clear days in every month; it is chosen without looking at PM2.5. 634 valid days.

| Where in v1.0.0 | Published | Corrected |
|---|---|---|
| README, Summary, 4.2, 7, 8 | dry season 39–67 % | **43–70 %** (other reasonable variants: 39–74 %) |
| 4.2 | lower bound by month: Nov 7 %, Dec 29 %, Jan 46 %, Feb 53 %, Mar 42 % | Nov 22 %, Dec 39 %, Jan 50 %, Feb 53 %, Mar 42 % |
| 4.2 | lower bound by season: 27 % (2024-25) to 47 % (2021-22) | 27 % (2024-25) to 51 % (2021-22) |
| 6.2 | observed range for window F2: 55–80 % | 54–78 % |

The main message holds: desert dust makes up about half to two thirds of dry-season PM2.5. The numbers change most in November.

## 2. Model optics

**Error.** The mass extinction efficiency used to compute the model aerosol optical depth was too high for the finest dust bin
(2.5 instead of 1.33 m²/g). Model AODs were therefore too high by a factor of about 1.45.

| Where in v1.0.0 | Published | Corrected |
|---|---|---|
| README, 6.2, 7 | March 2021 (F2), recalibrated AFWA: desert share 60 % (47–81 %) | **86 % (68–116 %)**; still overlaps the observed range, with the central value above its upper bound |
| 6.1 | column over N'Djamena ×2 to ×4 compared with MODIS and CAMS in the clean season | ×1.3 to ×2.1 |
| README, 7 | optics "ruled out by a test" | wrong: the optics were at fault |

## 3. Description of the MODIS product

| Where in v1.0.0 | Published | Corrected |
|---|---|---|
| 2.3, 8 | "MODIS Deep Blue" | merged Dark Target / Deep Blue aerosol optical depth (land and ocean), MODIS Collection 6.1 (MOD04_L2, MYD04_L2), as given by the NASA Worldview metadata of the GIBS layers read. Data and calculations are unchanged; over the desert the merged product uses Deep Blue. |

## 4. Dust entering through the domain boundaries

Section 6.5 estimated this dust (about 11 % of the model emission over F2). It has since been measured with a WRF-Chem
simulation with no emission and CAMS dust at the boundaries: on its own, it gives about 5.5 to 9 % of the desert share in N'Djamena
in the three simulated windows (report of `bodele-dust-scheme`, Section 8; doi:10.5281/zenodo.25277627). Because CAMS dust near the ground
is much finer than measured in the Sahel, the true boundary share lies between about 1 and 12 %; it remains minor.

## 5. Clock of the monitor data and storm hours (version 1.0.2)

An independent audit (19 December 2026) found two problems in the hourly PM2.5 series `donnees/ambassade_pm25_finale.csv`.
They replace the corrected values of Section 1.

**Clock.** The series combines two copies of the same measurement: OpenAQ first, and the AirNow archive to fill its gaps.
In four periods, OpenAQ dates each value one hour too early: September to 5 November 2022, 12 March to April 2023,
5 November 2023 to 3 November 2024, and from 9 March 2025. The switches inside continuous data fall on the changes of daylight-saving time in the United States; the other limits are data gaps.
The AirNow copy agrees at 100 % with the official 2021 file (Yarber, 2025, doi:10.5281/zenodo.16455539), and the airport visibility
confirms which copy is wrong. OpenAQ is now shifted by one hour in these periods (`scripts/mesures/fusion_finale.py`).
Daily means hardly change, but some gaps had been filled with a copy of the previous hour. 35,049 hours remain (34,775 with no quality flag).
The monitor was off from 13 April to 8 August 2023. From 9 August to the end of September 2023, the two copies share too few hours to check the clock
(the few common hours show no shift); these values are left unchanged.

**Storm hours.** The monitor cannot report more than 985 µg/m³ (its ceiling) in strong dust storms. These hours, and a few others flagged by quality control
(isolated peaks, values marked "invalid" in the official 2021 file), had been removed. They are now kept when an airport report
(METAR or SYNOP) within one hour gives a visibility of 5 km or less: 134 hours, of which 110 at the ceiling. The other flagged hours remain excluded
(64 hours with a visibility above 5 km or no report within one hour), as do the stuck values. Because 985 µg/m³ is a lower limit, the desert share is still slightly too low.
This rule was set after seeing the data.

| Where in v1.0.0 | Published | Corrected in v1.0.1 (Section 1) | Corrected in v1.0.2 |
|---|---|---|---|
| README, Summary, 4.2, 7, 8 | dry season 39–67 % | 43–70 % (variants 39–74 %) | **46–71 %** (variants 42–75 %; 640 valid days) |
| 4.2 | lower bound by month: Nov 7 %, Dec 29 %, Jan 46 %, Feb 53 %, Mar 42 % | Nov 22, Dec 39, Jan 50, Feb 53, Mar 42 % | Nov 23, Dec 41, Jan 53, Feb 55, Mar 45 % |
| 4.2 | lower bound by season: 27 % (2024-25) to 47 % (2021-22) | 27 % to 51 % | 27 % (2024-25) to 54 % (2021-22) |
| 6.2 | observed range for window F2: 55–80 % | 54–78 % | **64–83 %** (14 valid days; the storm of 27–28 March 2021 is now included) |
| 6.2 | F2, recalibrated AFWA: 60 % (47–81 %) | 86 % (68–116 %) | unchanged (hours without quality flag); still overlaps the observed range, with the central value above its upper bound |
| Summary, 3.1 | 90 µg/m³ on average; 131 µg/m³ in the dry season (November–April) | — | **93** and **136 µg/m³** |
| 3.1 | maximum in February–March: 155–157 µg/m³ | — | 164–166 µg/m³ |
| 3.2 | CAMS underestimates by 41 % (54 against 92 µg/m³ over 11,604 hours); correlation 0.54 hourly, 0.74 daily | — | 41 % (55 against 93 µg/m³ over 11,620 hours); 0.57 hourly, 0.76 daily |
| Summary | mean about 18 times the WHO annual guideline | — | about 19 times |
| 2.1 | coverage: 34,797 of 40,685 hours (85.5 %), 1,435 days with at least 18 valid hours | — | 34,775 hours (85.5 %) and 1,436 days without quality flag; 34,909 hours and 1,443 days with the storm hours |
| 3.1 | diurnal cycle: peaks at 08:00 (82 µg/m³) and 20:00 (109) | — | 08:00 (85) and 20:00 (111); afternoon minimum unchanged (34–37) |
| 4.1 | monthly local floor of the upper bound: 38 to 59 µg/m³ | — | 31 to 48 µg/m³ |
| 4.1 | check of the assumption "the local level does not change on dust days": evening peak (19–21 h minus 14–16 h) 94 µg/m³ on clear days, 93 on dust days | — | **79 on clear days, 99 on dust days** (clear and dust days of the corrected range). The check no longer supports the assumption: either local pollution is higher on dust days, or the dust itself arrives in the evening. The upper bound rests on an assumption that is not confirmed. |
| 4.2, 6.1 | observed range by window: F1 30–55 %, F2 55–80 %, F3 25–54 %, F5 19–57 % | F2 only: 54–78 % | F1 34–66 %, F2 64–83 %, F3 38–57 %, F5 24–59 %; the verdicts of the table in 6.1 do not change |
| 6.2 | F2: hazy days 18–23/03, observed dust 0–139 µg/m³ (mean of the bounds 22–85); 26/03 observed 166–200 | — | 0–133 µg/m³ (31–83); 26/03: 159–194 |
| 6.4 | nudging test: observed background days 22–85 µg/m³, episode days 217–263 µg/m³ | — | 31–83 and 327–380 µg/m³ (the storm of 27–28 March is now included); the other lines of that table (days within the range, correlation with its middle) used the old range and were not recomputed; the verdict of the test (failure) does not depend on them |

Other values derived from the old observed range (upper bounds of the variants, day-by-day values) change accordingly; the corrected day-by-day values
are in `synthese/fourchette_v2_jours_S6.csv` of `bodele-dust-scheme` (version 1.0.1).

Unchanged: the hourly median (50 µg/m³), the rainy-season mean (26 µg/m³), the share of days above the WHO guidelines (95 % above 15 µg/m³, 66 % above 45).
With the method of v1.0.0 (no flagged hour kept) but the clock corrected, the desert share would be 43–69 %.
The new values come from the scripts of `bodele-dust-scheme` version 1.0.1 (`fourchette_observee_v2.py`, `statistiques_pm25.py`).

The main message holds and is slightly stronger: desert dust makes up about half to two thirds of dry-season PM2.5.
