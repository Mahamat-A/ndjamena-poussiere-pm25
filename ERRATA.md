# Errata to report v1.0.0 (December 2026)

Follow-up work on a dust emission scheme for Bodélé ([doi:10.5281/zenodo.25277628](https://doi.org/10.5281/zenodo.25277628),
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
simulation with no emission and CAMS dust at the boundaries: on its own, it gives 5 to 10 % of the desert share in N'Djamena
in the three simulated windows (report of `bodele-dust-scheme`, Section 8; doi:10.5281/zenodo.25277628).
