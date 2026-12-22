# Desert dust in N'Djamena (Chad) PM2.5: what the observations say, and why a regional model cannot yet quantify it

*Mahamat Ali Ousmane — version 2.0.0, December 2026. This version replaces versions 1.0.0 to 1.0.2; what changed is listed in Section 10.*

---

## Summary

PM2.5 in N'Djamena is very high: **93 µg/m³ on average, and 136 µg/m³ from November to April**, at the US Embassy monitor (2020–2025). The mean is about 19 times the WHO annual guideline (5 µg/m³; WHO, 2021). Two sources mix: **desert dust** (Sahara, Bodélé Depression) and **local pollution** (combustion, dust raised in the city).

**Main result, from observations alone.** We compare days with and without dust, using the Embassy PM2.5 and the airport weather reports (November to March, 639 days). Desert dust makes up **between 35 % and 71 %** of measured PM2.5. If a single figure is needed, we say **about half** (53 %, the middle of the range, ±18 points); this is a convention, not a measurement (Section 4.5). The share changes from month to month: 7–58 % in November, 49–76 % in February.

**How firm are the two limits?** They depend on how dust days and clear days are defined, and our definition was adopted after an audit of a first draft (Section 4.1). With other reasonable choices, the lower limit goes from 24 % to 46 % and the upper limit from 66 % to 75 %. The lower limit assumes that local pollution is not higher on dust days than on other days; our main check supports this. It counts dust only on days when dust is seen at midday, so thin dust on other days is left out.

**The model does not narrow this range.** We ran WRF-Chem (27 and 9 km, AFWA dust emission, ERA5 meteorology) and corrected several errors in its inputs and in our own processing. In the only window computed with the corrected configuration (18–31 March 2021), simulated dust is 88 % of measured PM2.5, against 59–84 % observed. Other defensible choices of scaling and particle size give anything from 38 % to 105 %. This average also hides two opposite errors: the model has almost no dust before the storm and too much during it, and it is within the observed range on **none of the nine dust days**. **We therefore give no model-based share.**

Three findings are useful to other users of this configuration:
1. with the clay map shipped with WRF, the AFWA scheme makes an area north of Faya-Largeau emit 3 to 5 times more dust per km² than the Bodélé Depression, which the satellites do not show;
2. the AFWA scheme puts about 2.5 times more mass in its finest size bin than the size distribution it is based on, once that distribution is integrated over the bin;
3. the PM2.5 computed by WRF-Chem (geometric diameter) overestimates dust PM2.5 by a factor of about 1.6 to 2.4 when it is compared with a BAM-1020 monitor (aerodynamic diameter).

---

## 1. Context and objective

N'Djamena is heavily polluted by particles in the dry season, from two origins:
- **desert dust**, from the Sahara, usually attributed mainly to the Bodélé Depression, about 600 km to the north-east;
- **local sources**: combustion (wood and charcoal, waste, generators, traffic) and dust raised by human activity, as many roads are unpaved.

**N'Djamena in brief.** Capital of Chad, in the Sahel (12.1° N, 15.0° E, 295 m above sea level), on the Chari river where the Logone joins it, facing Kousséri (Cameroon). About 2 million inhabitants (UN estimate for the urban area: 1.9 million in 2025; United Nations, 2025), against about 950,000 at the 2009 census. The climate is hot and semi-arid: about 510 mm of rain per year (1991–2020), almost 90 % of it from June to September. From November to March there is practically no rain and the wind blows from between north-west and north-east in 68 to 89 % of the reports that give a direction, depending on the month. This is the Harmattan, which crosses the desert and the Bodélé Depression. The mean daily maximum temperature goes from 31 °C in August to more than 42 °C in April (airport reports, 2020–2025). Lake Chad lies about a hundred kilometres to the north-west.

![Location](../figures/fig_situation.png)
**Figure 1.** a) Location of N'Djamena, the Bodélé Depression and the model domains (terrain above 1,000 m in grey). Dotted boxes: the two areas compared in Section 5.2. b) Monthly mean PM2.5 at the US Embassy, 2020–2025 (orange: November to April).

**Objective:** estimate the share of desert dust in measured PM2.5, first from observations, then with a regional model checked against independent observations.

**Earlier work.** To our knowledge, the only published evaluation of a chemistry-transport model against the N'Djamena monitor is Yarber and Jenkins (2026). With WRF-Chem/GOCART at 20 km, for 2021, they find a mean daily bias of **+86 µg/m³** in the dry season (correlation 0.63), attributed mainly to excess dust. They show a *simulated* monthly split between dust and other particles for N'Djamena. We found no split based on observations. For comparison, crustal dust made up 24 % of PM2.5 in Bamako in January 2009 (Doumbia et al., 2023; filters, traffic site).

**Vocabulary.** *Version 2.0.0* is the version of this report. *v2* and *v3* are two configurations of the model. *F1, F2, F3* and *F5* are the four 14-day windows that were simulated.

## 2. Data

### 2.1 US Embassy PM2.5
- **Instrument:** BAM-1020, AirNow programme. It is the only long ground PM2.5 series we found for N'Djamena.
- **Series:** two public copies of the same measurement, the AirNow archive and OpenAQ (site 8553). AirNow is used first, OpenAQ where AirNow is missing.
- **Clock.** All times in our file are UTC and mark the **end** of the measured hour. AirNow gives the start of the hour in GMT (AirNow, *Hourly Data File* fact sheet), so one hour is added. OpenAQ changes its clock several times: until June 2022 it is one hour late whenever Europe is on summer time, and it is one hour early from 5 November 2023 to 20 March 2024. We corrected these periods; one hour is lost at the October clock change in 2020 and in 2021. A check against outside references, sunset and airport visibility, confirms the result: in our file, the evening rise of PM2.5 comes 0.4 to 0.7 hours before sunset in every period where the clock is known, whereas in the raw OpenAQ data this goes from −1.3 to +0.6 hours (`scripts/mesures/verifier_horloge.py`). From 9 August to 4 November 2023 the two copies disagree and the clock may be wrong by one hour.
- **Quality control:** values at the ceiling of the monitor (985 µg/m³), values stuck for at least four hours, isolated peaks, and values marked invalid or suspect in the official 2021 file (Yarber, 2025) are flagged: 275 hours. Eight slightly negative values are removed.
- **Storm hours.** The BAM-1020 cannot report more than 985 µg/m³, and it also writes 985 when a measurement fails. Removing all these hours would remove the strongest dust storms. A flagged hour is therefore kept when an airport report within one hour gives a visibility of 5 km or less: 136 hours, of which 111 at the ceiling. Real storms are the likely explanation: 109 of these 111 hours have a neighbouring hour above 500 µg/m³. But 43 of the 136 are marked invalid or suspect in the official 2021 file, including all 17 kept in window F2. The effect of leaving the flagged hours out is given in Section 4.3 for the whole period and in Section 6.1 for window F2. The other flagged hours are not used, nor are values stuck below the ceiling.
- **Coverage:** 2 August 2020 to 24 March 2025: **34,901 hours used** out of about 40,700 (86 %), and **1,441 days** with at least 18 hours. The monitor was off from 13 April to 8 August 2023.

### 2.2 Weather reports
**NOAA ISD** (SYNOP and METAR reports; Smith et al., 2011): visibility, present weather, wind, temperature. The whole period is used for N'Djamena airport; 15 stations in Chad, Niger and Cameroon are used to evaluate the model's weather, among them Faya-Largeau.

### 2.3 Satellites
- **MODIS** (Terra ~09:30 UTC, Aqua ~12:30 UTC): aerosol optical depth (AOD) at 550 nm, **all aerosols**, whole column, daytime and clear sky only. This is the merged Dark Target / Deep Blue product, Collection 6.1 (Levy et al., 2013), read from NASA GIBS images by decoding the colour scale; over the desert it uses Deep Blue.
- **SEVIRI Dust RGB** (Meteosat, EUMETView): infrared signature of **dense** dust, day and night. It does not see a thin haze.

### 2.4 CAMS (EAC4 reanalysis, 3-hourly)
PM2.5, total AOD and dust AOD, at N'Djamena and over the domain (Inness et al., 2019). **It is a model** that assimilates satellite AOD. We use it as a point of comparison, never as the truth.

### 2.5 What each observation measures

| Source | Measures | Cannot tell, on its own |
|---|---|---|
| Embassy | PM2.5 at the ground, all origins | the origin of the particles |
| MODIS | all aerosols in the column, daytime, clear sky | emission, altitude, type of aerosol |
| SEVIRI | presence of dense dust | emission; a thin haze |
| Visibility, present weather | transparency of the air near the ground; dust reported by the observer | the column; a mixture of causes |

**None of them measures emissions.** They tell where and when there is aerosol, not why.

## 3. What the observations say

### 3.1 Levels, seasons, daily cycle
- **Mean:** 93 µg/m³; hourly median 50.
- **Seasons:** **136 µg/m³ from November to April**, **26 in the rainy season** (June–September); maximum in February and March (164 and 166).
- **WHO guideline:** 95 % of days exceed 15 µg/m³, the daily guideline for PM2.5.
- **Daily cycle** (medians, local time): two peaks, at 08:00 (83) and 19:00 (130), and two low points, around 04:00 (32) and between 13:00 and 16:00 (34–37). This is what local emissions trapped in a shallow layer of air in the morning and evening would give.

### 3.2 CAMS against the measurements
- Over 11,618 common hours, **CAMS is 43 % too low** (55 against 96 µg/m³). The correlation is 0.56 hourly and 0.76 daily.
- From November to March, on the 659 days when dust makes up at least half of the CAMS AOD, the daily correlation is 0.72. On the 44 other days it is 0.05: CAMS follows the dust episodes, not the local pollution.

### 3.3 From Bodélé to N'Djamena (10 windows of 14 days, 2020–2025)
For each dry season, we chose one window with little dust and one with dust storms, from the frequency of dust reported at the airport.
- **MODIS:** AOD falls by a factor of 6 to 14 between Bodélé and N'Djamena in windows with little dust, and by 2.7 to 3.5 in three of the five storm windows (8 and 11 in 2022-23 and 2023-24). The plume stretches to the west-south-west: **N'Djamena lies on its edge.**
- **SEVIRI** (window F5, hourly): dense dust 7 % of the time over Bodélé, 1 % over N'Djamena.
- **Visibility of 5 km or less at the airport:** 2 to 14 % of METAR reports in windows with little dust, 54 to 67 % in storm windows (27 % in 2024-25).

![Observed gradient from Bodélé to N'Djamena](../figures/fig_gradient_observe.png)
**Figure 2.** From Bodélé to N'Djamena, observations only. a) Decrease of MODIS AOD from Bodélé to three arrival areas, for the 10 windows; b) mean MODIS AOD along the three axes; c) daily cycle of the 10 m wind observed at Faya-Largeau and N'Djamena. In b), in storm windows, the AOD towards N'Djamena rises again to about 1.1 some 360 km from Bodélé; we did not look for the cause.

## 4. Desert share from observations alone (main result)

### 4.1 Method
The PM2.5 monitor does not tell dust from smoke. We use the airport reports to sort the days, then compare them. A day (UTC) is used if it has at least 18 hours of PM2.5 and 6 METAR reports between 06 and 18 UTC: **639 days** from November to March, 2020-21 to 2024-25.

**Why midday.** "Dust" or poor visibility is reported mostly around sunrise and sunset (Figure 3a): 36 % of the METAR reports at 07 UTC and 46 % at 18 UTC, but 7 % between 13 and 15 UTC. The evening reports come with weak winds (median 2.6 m/s), when local pollution is trapped near the ground and also lowers visibility. On 195 days, dust is reported only in the morning or evening. These days look like clear days, not like dust days: their afternoon PM2.5 is 47 µg/m³, against 37 on clear days and 83 on days with dust at midday (Figure 3b), and the CAMS dust AOD is the same as on clear days (0.10, against 0.20). A report outside midday is therefore not enough to call a day a dust day.

**The two limits.** Each one rests on an assumption about local pollution (table below).

- **Lower limit.** A *dust day* is a day when dust is seen **at midday, between 09 and 16 UTC**: dust or dry haze reported by the observer (present-weather codes 05–09 and 30–35), or METAR visibility of 5 km or less without rain or fog. There are **272 dust days** (mean 198 µg/m³) and 367 other days (mean 88). The local level is the median PM2.5 of the other days within 15 days (53 to 162 µg/m³ for the dust days). On dust days, what exceeds this level is counted as desert dust. On the other days, nothing is counted.
- **Upper limit.** We take the **172 days that are clear from 06 to 18 UTC** (no dust, smoke or haze reported, METAR visibility of at least 6 km; mean 74 µg/m³). On these days, PM2.5 rises above its daily low level (10th percentile) because of local sources. The median of this rise, month by month, gives a local floor (31 to 46 µg/m³). Everything above it is counted as desert dust, every day.

Visibility is read from the METAR reports only, because the SYNOP reports often give 10 km by default. The visibility of 6 km is the highest that leaves at least three clear days in each month.

**This definition was not fixed in advance.** We adopted it on 22 December 2026, after an audit of a first draft had shown the problem described above and had given shares of 35–66 % and 39–68 % for two similar definitions (Section 10).

| Limit | Assumption | If it is wrong |
|---|---|---|
| lower | local pollution is **not higher** on dust days than on other days | the lower limit is too high |
| lower | there is **no desert dust** on the other days | the lower limit is too low |
| upper | local pollution is **not much lower** on dust days than on clear days | the upper limit is too low |

![Test of the method](../figures/fig_test_niveau_local.png)
**Figure 3.** a) Share of METAR reports with dust or visibility of 5 km or less, by hour, November to March, 2020-21 to 2024-25. b) Afternoon PM2.5 for three types of days. c) Evening increase of PM2.5 on dust days and on other days, for all days and for three classes of evening wind (number of days in brackets; Section 4.4).

![How the range is built](../figures/fig_part_desertique_observee.png)
**Figure 4.** a) How the two limits are built, season 2021-22. b) Observed desert share by month, 2020–2025.

### 4.2 Results
**November to March: 35 to 71 %.**

| By month | Nov | Dec | Jan | Feb | Mar |
|---|---|---|---|---|---|
| Desert share (%) | 7–58 | 32–67 | 36–74 | 49–76 | 34–71 |

| By season | 2020-21 | 2021-22 | 2022-23 | 2023-24 | 2024-25 |
|---|---|---|---|---|---|
| Desert share (%) | 39–71 | 43–73 | 34–70 | 36–73 | 16–63 |

| Window (used to judge the model) | Period | Dust days | Observed desert share |
|---|---|---|---|
| F1, little dust | 6–19 January 2021 | 1 of 13 | 4–63 % |
| F2, dust storms | 18–31 March 2021 | 9 of 14 | 59–84 % |
| F3, little dust | 19 December 2021 – 1 January 2022 | 8 of 13 | 31–58 % |
| F5, little dust | 9–22 December 2022 | 2 of 13 | 16–59 % |

The windows were chosen before this definition of a dust day. F3 was chosen as a window with little dust, but dust is seen at midday on 8 of its 13 days.

### 4.3 How solid is the range?

| Lower limit, other choices | % | Upper limit, other choices | % |
|---|---|---|---|
| **Reference** | **35** | **Reference** | **71** |
| dust seen between 08 and 16 UTC | 36 | clear days with visibility of at least 7 km | 75 |
| dust seen between 10 and 16 UTC | 32 | present weather read from METAR only | 70 |
| dust seen between 12 and 15 UTC | 28 | both changes together | 73 |
| dust seen between 06 and 18 UTC | 46 | clear from 05 to 17 UTC | 69 |
| METAR reports only (in practice, visibility of 5 km or less) | 24 | clear from 06 to 16 UTC | 68 |
| local level from days clear all day | 39 | clear all 24 hours | 72 |
| mean instead of median | 33 | floor from all days without dust at midday | 66 |
| storm hours left out | 31 | mean instead of median | 67 |
| | | storm hours left out | 69 |

With 7 km, only 24 clear days remain, one of them in February; the median of the whole winter is then used for that month. With 8 km, 11 days remain in five winters and the upper limit would be 83 %: this is too few days, and we do not use it.

- **Sampling error.** Drawing whole months at random (25 months, 3,000 times) gives a 95 % interval of 27–41 % for the lower limit and 67–74 % for the upper limit. The local level is not recomputed at each draw.
- **Test on the other days.** If days without dust at midday are treated as dust days, the method finds 18 % of "desert dust", because negative differences are set to zero. Without this step, and with the mean instead of the median, it finds 1 %. Applied together to the lower limit, these two changes give 32 % instead of 35 %.

### 4.4 The assumption behind the lower limit
Local pollution shows up in the evening, when people cook and drive and the air becomes stable. We measure the **evening increase**: PM2.5 at 19–21 h minus PM2.5 at 14–16 h, local time (hours without quality flag).
- It is **smaller on dust days**: median 79 µg/m³ against 107 on the other days (difference −28, 95 % interval −43 to −14), in each of the five months. This supports the assumption.
- Part of this comes from the wind, which is stronger on dust evenings (3.1 against 2.5 m/s) and disperses local pollution. For the same wind the difference disappears, except on calm evenings (below 2.4 m/s), when the increase is larger on dust days (204 against 162 µg/m³; 49 dust days, one in six). Dust arriving or being trapped in the evening could also explain this.

The effect of a wrong assumption would be moderate:

| Local pollution on dust days, compared with other days | −25 % | same | +10 % | +25 % |
|---|---|---|---|---|
| Lower limit | 41 % | 35 % | 32 % | 29 % |

### 4.5 What the range does not say
- It relies on **one station**, and on visibility and weather reports made by observers.
- **Half of the dust days rest on the observer alone.** On 135 of the 272 dust days, dust appears in the SYNOP reports, but no METAR between 09 and 16 UTC reports it or gives a visibility of 5 km or less. These days lie between the clear days and the other dust days: median PM2.5 of 129 µg/m³, against 67 and 210; CAMS dust AOD of 0.17, against 0.10 and 0.26. They bring 9 of the 35 points of the lower limit.
- **"Desert dust" here means all the extra PM2.5 on dust days.** It can include dust raised in or near the city by the same wind.
- **"Local pollution" means everything else.** It can include smoke from distant fires, and thin desert dust that is not seen at midday.
- **November is the least certain month:** only 13 of its 125 days have dust at midday.
- Smoke does not seem to explain the dust days: in CAMS, organic matter and black carbon make up 16 % of the extra AOD of dust days in November and 11 % from December to March (`fumees_novembre.py`).

**In short:** from November to March, desert dust makes up between about a third and about 70 % of PM2.5. With other reasonable choices, this becomes a quarter to three quarters.

**If a single figure is needed: about half (53 %, ±18 points).** This is the middle of the range. The data do not show that it is more likely than another value of the range. We choose it because, if the true share lies between the two limits, the error is then at most 18 points; any other figure could be further from the truth. It is more stable than the limits: with the other choices of Sections 4.3 and 4.4, it stays between 45 and 60 %, and drawing whole months at random gives a 95 % interval of 47–57 % (`chiffre_unique.py`). It holds for the five winters together, not for one month or one winter: the middle is 32 % in November and 62 % in February, and 39 % in 2024-25. It should always be quoted with the range.

## 5. Modelling

### 5.1 Configurations
Two configurations are discussed. **v2** is the first complete one, run on four windows (F1, F2, F3, F5). **v3** has the corrected sources and was run on F2 only.

| Element | Choice (v3) |
|---|---|
| Model | WRF-Chem 4.7.1 (Skamarock et al., 2019), with one modified line (Section 5.2, item 4) |
| Meteorology | ERA5 (Hersbach et al., 2020), initial and boundary conditions; no nudging (tested in Section 6.4) |
| Domains | 27 km (3.6–24.9° N, 3.8–28.2° E) and 9 km (9.9–17.8° N, 11.9–20.1° E) |
| Boundary layer / land surface | MYNN / Noah |
| Dust emission | AFWA (`dust_opt=3`; LeGrand et al., 2019), clay removed from the efficiency β; vegetation mask (`dust_veg=1`: no emission where the vegetation fraction is 5 % or more) |
| Source map | erodibility of Ginoux et al. (2001) × weights derived from SEVIRI (Section 5.3) |
| Chemistry | `chem_opt=300`, dust only, no effect of dust on the weather |
| Deposition | dry deposition and settling; no wet scavenging |
| Dust at the start and at the domain boundaries | **none** |
| Emission strength | run with `dust_alpha` = 368.7, then rescaled on MODIS to 343.5 (Section 5.4) |
| Dust PM2.5 | 0.72 × size bin 1 (from 0.57 to 0.86; Section 5.2, item 6) |

**Areas used below:** Bodélé 16–17.8° N, 16.5–19° E; area north of Faya-Largeau 17.8–20° N, 17–21° E; Kanem 13–16° N, 14–18° E; band on the way to N'Djamena 14.1–16.1° N, 16.2–18° E.

### 5.2 Errors found and choices made
Runs made before items 1 and 2 were corrected were discarded.
1. **No dry deposition of dust** with `chem_opt=401`: the code does not allow it. We use `chem_opt=300`.
2. **Clay and sand were zero** in the input files. They were rebuilt; the values of each input are now checked.
3. **Zero or negative initial soil moisture** in some layers. Noah makes these cells wet within three days, and they stop emitting. In v3 such values are replaced by the smallest positive value of the same cell. **The v2 runs were not repeated:** they still contain such cells (0.1 to 1.5 % of the land cells of the 27 km domain, 0.3 to 5.7 % of the 9 km domain).
4. **Clay was driving the source map.** In AFWA, the efficiency of dust emission grows very fast with clay: β = 10^(13.6 × clay − 6), clay being a mass fraction limited to 0.20 (after Marticorena and Bergametti, 1995). The clay map shipped with WRF gives 23 % north of Faya and 6 % over Bodélé (medians); the mean β is then 14 times larger north of Faya.
   - In v2, the area north of Faya emitted 23 to 27 % of the dust of the whole domain and the Bodélé area 3 to 5 %: 5 to 9 times more in total, 3 to 5 times more per km². The satellites do not show this. In F2, the MODIS AOD is 0.32 north of Faya and 1.34 over Bodélé. Cells at the clay limit made 75 to 78 % of all emission.
   - Another global map, SoilGrids 2.0 (0–5 cm, while the WRF map is for 0–30 cm), gives 20 % for Bodélé and 18 % north of Faya. For Bodélé, the two maps differ by a factor of 3 for clay, and of about 14 for the mean β.
   - **We removed clay from β**, using the form printed in LeGrand et al. (2019): β = 10^(0.134 × clay − 6), clay as a fraction, which is almost constant. The printed form and the code differ by a factor of 100 in the coefficient. The code follows the usual form, so our change is **a modelling choice, not the correction of a bug**. Clay still acts on saltation and on the moisture threshold; compared with a uniform clay content, this favours Bodélé over the area north of Faya by a factor of 2.2 to 2.6.
5. **Source map.** Even without clay in β, the erodibility map hardly separates Bodélé from a band of soils on the way to N'Djamena (0.84 against 0.73), where SEVIRI sees 7 to 40 times less dense dust in quiet periods. We added weights from SEVIRI (Section 5.3).
6. **Definition of PM2.5.** The model cuts at a *geometric* diameter of 2.5 µm. The BAM-1020 cuts at an *aerodynamic* diameter of 2.5 µm, which for dust is about 1.6–1.9 µm geometric. With the size distribution of Kok (2011), only 0.57 to 0.86 of size bin 1 should be counted (central value 0.72), depending on the shape of the particles. The PM2.5 that WRF-Chem computes (bin 1 + 0.38 × bin 2) is then 1.6 to 2.4 times too high for dust.
7. **Size bins of the emission.** AFWA gives each of its five size bins a fixed share of the emitted mass (0.107 for the finest). We reproduce these values with the distribution of Kok (2011) taken at **one** diameter per bin. Integrated over each bin, the same distribution gives 0.044 to the finest bin, 2.5 times less. Our runs use the values of the code; Section 6.2 gives the effect.
8. **Optics (an error of ours).** To compare the model with MODIS, dust mass is converted to AOD. We first assumed a uniform size distribution inside each bin, which made the finest bin too efficient (2.5 instead of 1.33 m²/g) and all model AODs about 1.45 times too high. All values below use the size distribution of Kok (2011).

![Clay and emission](../figures/fig_diag_argile.png)
**Figure 5.** Clay and AFWA emission (item 4): a) clay in the WRF input map; b) SoilGrids 2.0 clay on the same grid; c) β as a function of clay, and its value for the median clay of each area with both maps (for the medians, the gaps in β are larger than between the mean values given in item 4). Mourdi: 15.5–20° N, 21–24° E.

![Definition of PM2.5](../figures/fig_pm25_aerodynamique.png)
**Figure 6.** Effect of the definition of PM2.5 (item 6, configuration v2): a) simulated dust PM2.5 divided by measured PM2.5 with the geometric cut-off (our first calculation: bin 1 + 0.286 × bin 2) and with the aerodynamic one (low, central, high); b) window F3, day by day. Hours without quality flag only, so the F2 values differ by two to three points from Section 6.1.

### 5.3 Source map derived from SEVIRI
- We counted how often SEVIRI shows dense dust at 09 UTC on 437 dry-season days **outside** all simulated windows, excluding terrain above 800 m. The weight is this frequency divided by the Bodélé median, kept between 0.05 and 1.
- **Why 09 UTC.** A first rule, using all hours, failed its own check: the band on the way to N'Djamena weighed as much as Bodélé, because SEVIRI also sees transported dust. The 09 UTC rule was chosen **after** seeing the frequencies by hour, but before any v3 simulation and without looking at N'Djamena. It has a physical basis: over the Sahara, 65 % of dust uplifts seen by SEVIRI start between 06 and 09 UTC (Schepanski et al., 2009), when the night-time low-level jet (Washington and Todd, 2005) mixes down to the ground (Washington et al., 2006).
- **Median weights:** Bodélé 1.00, band on the way 0.35, Kanem 0.13, north of Faya 0.05.
- **Consequence:** SEVIRI is no longer independent for judging the sources of the model.

![Source map](../figures/fig_carte_seviri_B.png)
**Figure 7.** Dust source map: a) erodibility of Ginoux et al. (2001); b) SEVIRI weight at 09 UTC; c) map used in v3. Nothing is coloured below 0.1.

### 5.4 Emission strength
The dust does not act on the weather, so concentrations are proportional to `dust_alpha`. The rule, fixed in advance, was to multiply it by the ratio of MODIS AOD to simulated dust AOD over 13–20° N, 10–24° E, **leaving out N'Djamena**, for the same satellite passes of window F2. The ratio is 0.93 (38,379 pixels), which gives `dust_alpha` = 343.5.

This number is less solid than it looks:
- **It averages opposite errors.** After rescaling, the model AOD is 2.3 times that of MODIS over Bodélé and 0.1 times in the east (13–20° N, 20–24° E).
- **MODIS sees all aerosols, the model only dust.** In CAMS, dust makes 83 % of the AOD over this area. Without the other aerosols, the ratio would be 0.77.
- **MODIS and CAMS disagree.** For the same quantity (total AOD), MODIS is 1.4 times CAMS. Scaling the model on CAMS dust gives a ratio of 0.53.

### 5.5 Criteria
Criteria 1 to 7 were written on 4 December 2026, before the results of the four windows, but after earlier test runs on the same windows. Criteria 8 and 9 were added on 8 December 2026, after the v2 results and before any v3 simulation.

1. deposition and emission are active;
2. the Bodélé / Kanem contrast in AOD is within a factor of 2 of MODIS;
3. AOD decreases from Bodélé to N'Djamena at least half as much as in MODIS;
4. the dust column over N'Djamena is between 0.5 and 2 times the MODIS AOD, at the satellite passes;
5. simulated dust PM2.5 does not exceed total measured PM2.5;
6. the daily correlation is at least 0.6, and the ratio of model to measurement in the afternoon is at most 1.5 times the mean ratio;
7. the 10 m wind bias is below 1 m/s;
8. **no compensation:** criteria 4 and 5 also hold separately for the half of the days with the lowest measured PM2.5 and for the other half;
9. the simulated desert share overlaps the observed range of Section 4.

**No desert share is given if one criterion fails.**

## 6. Model results

Shares and daily means use the same hours for the model and for the measurement; values over all hours are marked. They can be found in `synthese/resultats_modele_v2.txt`, `criteres_rapport_v2.txt` and `sensibilite_part_modele.txt`.

### 6.1 First configuration (v2)

| Window | Observed | Model (low / central / high) | Overlap | Criteria that fail |
|---|---|---|---|---|
| F1, little dust | 4–63 % | 37 / 46 / 55 % ² | yes | 3 (AOD ÷1.9, MODIS ÷14); 6 (r = 0.12) |
| F2, dust storms | 59–84 % | 37 / 47 / 56 % | no, **too low** ¹ | 8 (almost no dust on the days with the lowest PM2.5); 9 |
| F3, little dust | 31–58 % | 75 / 94 / 112 % | no, **too high** | 3 (÷1.4, MODIS ÷6); 9; 5 with the high value only (1.12) |
| F5, little dust | 16–59 % | 35 / 44 / 53 % ² | yes | 3 (÷1.6, MODIS ÷11); 4 (column 2.1 × MODIS); 6 (afternoon); 8 |

¹ *This depends on the storm hours. Without the 17 flagged hours, F2 keeps 12 days, 7 of them with dust. The observed share becomes 46–79 % and v2, with 36 / 45 / 54 %, overlaps it. Criterion 8 still fails.*

² *In F1, F3 and F5, one day does not have enough data to be counted in the observed share (Section 4.1), but its hours are in the model share. Without that day, F1 becomes 41 / 52 / 62 % and F5 becomes 36 / 45 / 54 %; F3 is almost unchanged. No verdict changes.*

**All four windows fail**, and the two that overlap do so for the wrong reasons: the sources are misplaced (Section 5.2, item 4), and in F1 the model does not follow the measurement from day to day. Over all hours, the dust column over N'Djamena is 1.3 to 2.7 times the CAMS dust AOD. These runs also contain the soil moisture error (Section 5.2, item 3).

![Observed range and model](../figures/fig_fourchette_finale.png)
**Figure 8.** Desert share of PM2.5: observed range without model (grey), first configuration (v2, blue) and corrected configuration (v3, orange). For the model, the dot is the central value and the bar covers **only** the definition of PM2.5; other choices are in Section 6.2.

### 6.2 Corrected configuration (v3), 18–31 March 2021
**On average**, dust PM2.5 is 247 µg/m³ against 281 µg/m³ of total measured PM2.5: **88 %**, against 59–84 % observed. This value depends strongly on choices that are all defensible:

| Choice | Desert share, model (low / central / high definition of PM2.5) |
|---|---|
| Reference: emission scaled on the total MODIS AOD | 70 / 88 / 105 % |
| Scaled on the MODIS AOD without the other aerosols | 58 / 73 / 87 % |
| Scaled on the CAMS dust AOD | 40 / 51 / 60 % |
| Emission bins integrated (Section 5.2, item 7), then scaled on MODIS | 38 / 48 / 57 % |

**The average also hides opposite errors:**

| µg/m³ | Measured PM2.5 | Observed desert dust | Model dust |
|---|---|---|---|
| 18 March, dust day | 182 | 82–136 | **25** |
| 19–23 March, no dust at midday | 117 | 0–72 | **4** |
| 24–30 March, storm | 429 | 313–383 | **474** |
| 31 March, dust day | 234 | 110–189 | **228** |

- **The model is within the observed range on none of the nine dust days.** It is within the range on the five other days, but only because the range starts at zero there. Without the 17 flagged storm hours, the observed share is 46–79 % and v3 gives 63 / 79 / 94 %; it is still outside the range on the 7 dust days that remain, by only 3 µg/m³ on 31 March.
- It peaks at night: 1,175 to 1,918 µg/m³ of dust PM2.5 on the seven nights from 24 to 31 March (18 to 06 UTC, all hours). During the storm, the model divided by the measurement is 1.5 at night and 0.5 in the afternoon.
- **These peaks are mostly the plume itself, arriving at night.** From afternoon to night, dust increases 5.4 times at the ground, but also 3.9 times in the whole column. CAMS has almost no such cycle.
- **Satellite passes miss this.** At 09 and 12 UTC the dust AOD over N'Djamena is close to CAMS (0.43 against 0.48); over all hours it is 2.6 times larger (1.37 against 0.53).
- **A small error in the position of the plume matters.** Over all hours of the storm, the mean is 525 µg/m³ at the monitor (474 on the hours with a measurement), but it goes from 316 to 764 within 100 km.
- The storm of 24 March starts weakly at about the right time (+3 h), but the strong rise comes 16 to 17 hours late.
- The daily correlation with the measurement is 0.70. It was 0.88 with v2, which was also within the observed range on three of the nine dust days (27, 29 and 31 March): correcting the sources did not improve the series at N'Djamena.

| Criterion | Result for v3 | |
|---|---|---|
| 1. processes | active | passed |
| 2. Bodélé / Kanem contrast | 1.16 (MODIS 1.10) | passed |
| 3. decrease to N'Djamena | ÷12 (MODIS ÷3.5) | passed as written, but the decrease is too strong |
| 4. column over N'Djamena | 0.66 × MODIS at the satellite passes | passed |
| 5. dust ≤ total PM2.5 | 0.88 (0.70–1.05) | passed for the central value |
| 6. time | r = 0.70; afternoon ratio 0.5 × mean ratio | passed |
| 7. wind | −0.7 m/s | passed |
| 8. no compensation | 7 days with the lowest PM2.5: column 0.19 × MODIS; 7 others: dust 1.10 × total PM2.5 | **failed** |
| 9. observed range | 70–105 % against 59–84 % | passed (overlap) |

![Window F2](../figures/fig_f2_v3_complet.png)
**Figure 9.** 18–31 March 2021 at N'Djamena. a) Hourly PM2.5 measured, and dust PM2.5 simulated with v3; triangles: hours at the ceiling of the monitor. b) Daily dust PM2.5: observed range and model.

**A rescaling multiplies everything by the same factor. It cannot correct this shape.**

### 6.3 Weather in the model
- **Against ERA5:** the low-level jet over Bodélé is too weak (at 925 hPa, −2.0 m/s in F2 and −3.9 m/s in F3). Over the source area and the path to N'Djamena, the vector difference in wind grows from about 3 m/s at the start to **4–7 m/s from the second day**.
- **Against the stations** (9 to 13 per window): median bias of the 10 m wind from −0.2 to +0.9 m/s. The model has almost no calm hours and its air is too dry. Its nights are 2 to 4 °C too cold at most stations, but **1.0 to 4.0 °C too warm at N'Djamena**. At Faya-Largeau the model wind is stronger than the station (+2.7 m/s in F1, +1.1 m/s in F5); part of the difference comes from comparing a point with a 27 km cell.

![Weather against ERA5](../figures/fig_eval_meteo_era5.png)
**Figure 10.** Model against ERA5: difference in mean wind speed at 925 hPa for F2 and F3, and growth of the vector difference with the day of simulation. Boxes: areas used in the tables of `eval_meteo_era5.txt`.

![Weather against stations](../figures/fig_eval_meteo_stations.png)
**Figure 11.** Model against the stations: mean 10 m wind (one point per station and window), and biases of wind and 2 m temperature by latitude, day and night.

### 6.4 Test: winds nudged towards ERA5
To see whether this drift explains the errors, window F2 was run again with winds pulled towards ERA5 above the boundary layer. Success required that the mean dust falls within the observed range on both halves of the days, that the storm of 24 March starts within 6 hours of the observed time, and that the daily correlation with the middle of the observed range reaches 0.7.

| | Without nudging | With nudging |
|---|---|---|
| Vector difference from ERA5 at 925 hPa (m/s) | 5.5 | 3.0 |
| Days within the observed range | 6 / 12 | 5 / 12 |
| Daily correlation | 0.70 | 0.69 |
| Mean dust, days with the lowest PM2.5 (µg/m³) | 13 | 19 |
| Mean dust, other days (µg/m³) | 227 | 191 |
| Delay of the storm of 24 March | 17 h | 19 h |

**The test fails.** The winds come closer to ERA5, but the dust hardly changes. Nudging the winds above the boundary layer does not correct the errors of this window. The test says nothing about the winds inside the boundary layer, which drive the emission.

*This table dates from 9 December 2026, and the outputs of the nudged run were deleted afterwards. It uses an earlier emission strength (`dust_alpha` = 239.8, before the correction of the optics), the observed range of that time, and 12 days, without the storms of 27 and 28 March. Both runs are treated in the same way, so they can be compared with each other, but not with Section 6.2.*

### 6.5 Where could the missing dust come from?
How much dust is missing before the storm is itself uncertain: on 18 March the observations show 82–136 µg/m³ and the model gives 25, but on 19–23 March the observed range starts at zero.
- **CAMS has more dust before the storm.** From 18 to 23 March its dust AOD over N'Djamena is 0.32, against 0.09 in the model. During the storm it is the opposite: 0.73 against 2.48.
- **The air comes from several sides.** With ERA5 winds at 925 hPa, 40 of the 48 back-trajectories of 18–23 March leave the domain: 21 through the east, 11 through the south, 7 through the north and 1 through the west, after a median of 77 hours. At 850 hPa only 17 of 48 leave it, all through the east.
- **Dust from the boundaries explains part of it.** We ran a simulation with no emission and CAMS dust at the boundaries. From 18 to 23 March it gives 16 to 24 µg/m³ at N'Djamena. Over three windows it gives 5.5 to 9 % of measured PM2.5. As CAMS dust near the ground is finer than the dust measured in the Sahel, the true value may lie between 1 and 12 % ([companion report](https://doi.org/10.5281/zenodo.25277627), Section 8).
- **Some may be raised on the way**, in eastern Chad. MODIS sees more there than the model (Section 5.4). *This is a hypothesis, and two results speak against a simple answer.* v2, which had about nine times more emission in the east, gave even less dust at N'Djamena before the storm (5 against 8 µg/m³). And the vegetation mask removes all emission in Ouaddaï and most of it in Batha, whatever the source map.

![Before the storm](../figures/fig_diag_brume_bords.png)
**Figure 12.** 18–23 March 2021, before the storm. Top: mean dust AOD in CAMS and in the model (v3), and back-trajectories from N'Djamena with ERA5 winds at 925 hPa (arrivals at 00 and 12 UTC only). Bottom: dust AOD over N'Djamena day by day, and share of the trajectories that left the domain.

## 7. Conclusions
1. **Desert dust makes up between 35 and 71 % of PM2.5 in N'Djamena from November to March**, from observations alone, with large differences between months; as a single figure, about half (53 %, ±18 points; Section 4.5). Other reasonable choices move the lower limit between 24 and 46 % and the upper limit between 66 and 75 %.
2. **The rest matters too.** Even with the upper limit, about 30 % of PM2.5 is not desert dust, and on days that are clear from morning to evening PM2.5 still averages 74 µg/m³, about five times the WHO daily guideline.
3. **The model does not narrow the range.** In the only window run with the corrected configuration, it is right on none of the nine dust days. Its mean goes from 38 to 105 % of measured PM2.5 depending on choices that are all defensible.
4. **What we know about the causes:**
   - corrected in all results: definition of PM2.5, optics;
   - corrected in v3 only: sources driven by an unreliable clay map, erodibility that does not single out Bodélé, soil moisture;
   - tested: nudging the winds above the boundary layer does not help; dust at the boundaries explains only part of the missing dust;
   - remaining: too much dust over Bodélé and too little in the east, a plume that reaches N'Djamena at night and too concentrated, its position, the mass given to the finest particles, and an amount of dust that differs by a factor of about 1.75 between a scaling on MODIS and a scaling on CAMS.

## 8. Limitations
- **One PM2.5 station**, one city.
- **The observed range is wide**, and depends on how a dust day is defined (Section 4.3). This definition was adopted after seeing results (Sections 4.1 and 10).
- **The clock of the monitor** had to be reconstructed; it may be wrong by one hour from 9 August to 4 November 2023 (two of the 639 days).
- **One window with the corrected configuration.** F1, F3 and F5 were not run again with v3, and still contain the soil moisture error.
- **Windows chosen for their extremes.** Results for a window do not apply to the whole season, and a model tends to look too high in quiet windows and too low in storm windows.
- **MODIS is not reliable over N'Djamena in quiet periods** (AOD 0.09–0.19 in F1, F3 and F5, close to its uncertainty; correlation with the monitor −0.09 to +0.09), and is doubtful over bright ground such as Bodélé.
- **SEVIRI is used to build the source map**, so it cannot judge it. The weight of the band on the way to N'Djamena is known within a factor of 2.
- **The model has no dust at its boundaries in v2 and v3, no local pollution, and no effect of dust on radiation.**

## 9. What should be done next
1. **A second PM2.5 station in N'Djamena, and chemical analysis of filters**, to separate dust from combustion directly. This is the only way to narrow the range for good.
2. **Time and concentration of the plume at N'Djamena:** comparison with lidar or soundings, and a test of another boundary-layer scheme over the source and along the path, not only near the city.
3. **Source map and vegetation mask in eastern Chad** (Ouaddaï, Batha, Ennedi).
4. **Dust from CAMS at the domain boundaries** in all simulations.
5. **A regional clay map**, and a report to the authors of the AFWA scheme on two points: the difference between the printed formula and the code, and the mass given to each size bin.

## 10. What changed since versions 1.0.0 to 1.0.2
The earlier versions contained errors. Versions 1.0.1 and 1.0.2 listed corrections in a separate file. Before publishing version 2.0.0, the whole study was audited again (22 December 2026): data, observed range, model and text. This version replaces the earlier ones, which remain in the history of the repository.

| | v1.0.0 | v1.0.2 | v2.0.0 | Reason |
|---|---|---|---|---|
| Desert share, Nov–Mar | 39–67 % | 46–71 % | **35–71 %** | dust seen only in the morning or evening is often local pollution |
| Hours dated one hour too early or too late | 48 % | 52 % | **rebuilt clock** | the two copies follow different clocks; our correction in 1.0.2 was itself wrong |
| Evening peak (local time) | 20:00, 109 µg/m³ | 20:00, 111 µg/m³ | **19:00, 130 µg/m³** | clock |
| Evening increase, dust / other days | 93 / 94 µg/m³ | 99 / 79 µg/m³ | **79 / 107 µg/m³** | clock; definition of a dust day |
| What it means for the lower limit | supports it | does not support it | **supports it** | as above |
| Mean PM2.5; Nov–Apr | 90; 131 µg/m³ | 93; 136 µg/m³ | **93; 136 µg/m³** | storm hours |
| Observed, March 2021 | 55–80 % | 64–83 % | **59–84 %** | definition of a dust day |
| Model share, March 2021 | 60 % (47–81) | 86 % (68–116) | **88 % (70–105); 38–105 with other choices** | optics; size distribution of bin 1; all choices shown |
| `dust_alpha` of v3 | 239.8 | — | **343.5** | optics |
| Model against observation | "reproduces the mean" | overlaps | **right on none of the 9 dust days** | as above |
| First configuration in F2 | "overlaps at one edge" | — | **does not overlap**, unless the flagged storm hours are left out | as above |
| Criterion 8 in v2 | fails in the four windows | — | **fails in F2 and F5** | optics, definition of PM2.5 |
| Dust column, windows with little dust (v2) | ×2 to ×4 MODIS and CAMS | ×1.3–2.1 | **×1.3–2.1 MODIS, ×1.8–2.7 CAMS** | optics |
| Region that emits too much in v2 | "Djourab" | "Djourab" | **north of Faya-Largeau** | wrong name: the Djourab lies further south, partly inside our Bodélé area |

**Rules set after seeing results.** Most rules were written before the calculation (they are in the header of the scripts). These were not:
- the definition of dust days at midday and the two separate sets of days for the two limits: written on 22 December 2026 before computing the new range, but after an audit had shown the problem and given shares of 35–66 % and 39–68 % for two similar definitions;
- all the variants of Section 4.3 and the tests of Section 4.4;
- the single figure of Section 4.5 (53 %, the middle of the range), added when the range was known;
- the reading of visibility from METAR reports only, and the rule that sets the 6 km threshold: the rule does not use PM2.5, but it was written when the shares for 7 and 8 km were known;
- the rule that keeps the storm hours, and the clock of the two copies;
- the aerodynamic definition of PM2.5, adopted after the v2 results (it brings F3 from 1.64 to 0.94 for criterion 5);
- the removal of clay from β, chosen after the v2 results;
- the choice of the 09 UTC images for the source map (Section 5.3);
- criteria 8 and 9, added after the v2 results (Section 5.5);
- the correction of the optics;
- the rule used to judge the nudging test, changed once after a trial on incomplete outputs.

## 11. Data, code and reproducibility
- **The observed range can be recomputed from this repository alone** (Section 4, Figures 3 and 4): `scripts/fourchette_observee_v3.py`, `chiffre_unique.py`, `test_niveau_local.py`, `complements_observations.py`, `statistiques_pm25.py`, with the Embassy series and the airport reports in `donnees/`. The series itself can be rebuilt from the raw files in `donnees/brut/` (`scripts/mesures/fusion_finale.py`).
- **The model results** need the WRF-Chem outputs (several tens of GB), which are not deposited. The series and tables used in the text are in `synthese/` (the nudging test is in `archive_v1/`); the namelists of the two v3 runs and the modified line are in `wrf/`.
- Files superseded by this version are in `archive_v1/`.
- Folder names, some code comments and raw result files are in French; the README gives the main terms.
- **Data credits.** US Embassy PM2.5: US Department of State and US EPA (AirNow programme), through OpenAQ and the AirNow archive; preliminary data, not verified by the EPA; official 2021 file: Yarber (2025, CC BY 4.0). Airport reports: NOAA NCEI (ISD). MODIS: NASA (GIBS / Worldview). SEVIRI images: © EUMETSAT. SoilGrids: ISRIC. Rainfall normals: Météo Climat, through Wikipedia. Contains modified Copernicus Climate Change Service information (ERA5) and Copernicus Atmosphere Monitoring Service information (CAMS) [2026]; neither the European Commission nor ECMWF is responsible for any use of this information.

## References
- Doumbia, T. et al. (2023). Source apportionment of ambient particulate matter (PM) in two Western African urban sites (Dakar in Senegal and Bamako in Mali). *Atmosphere*, 14(4), 684. https://doi.org/10.3390/atmos14040684
- Ginoux, P., Chin, M., Tegen, I., Prospero, J. M., Holben, B., Dubovik, O., and Lin, S.-J. (2001). Sources and distributions of dust aerosols simulated with the GOCART model. *J. Geophys. Res.*, 106(D17), 20255–20273. https://doi.org/10.1029/2000JD000053
- Hersbach, H. et al. (2020). The ERA5 global reanalysis. *Q. J. R. Meteorol. Soc.*, 146(730), 1999–2049. https://doi.org/10.1002/qj.3803
- Inness, A. et al. (2019). The CAMS reanalysis of atmospheric composition. *Atmos. Chem. Phys.*, 19(6), 3515–3556. https://doi.org/10.5194/acp-19-3515-2019
- Kok, J. F. (2011). A scaling theory for the size distribution of emitted dust aerosols suggests climate models underestimate the size of the global dust cycle. *PNAS*, 108(3), 1016–1021. https://doi.org/10.1073/pnas.1014798108
- LeGrand, S. L., Polashenski, C., Letcher, T. W., Creighton, G. A., Peckham, S. E., and Cetola, J. D. (2019). The AFWA dust emission scheme for the GOCART aerosol model in WRF-Chem v3.8.1. *Geosci. Model Dev.*, 12, 131–166. https://doi.org/10.5194/gmd-12-131-2019
- Levy, R. C. et al. (2013). The Collection 6 MODIS aerosol products over land and ocean. *Atmos. Meas. Tech.*, 6(11), 2989–3034. https://doi.org/10.5194/amt-6-2989-2013
- Marticorena, B., and Bergametti, G. (1995). Modeling the atmospheric dust cycle: 1. Design of a soil-derived dust emission scheme. *J. Geophys. Res.*, 100(D8), 16415–16430. https://doi.org/10.1029/95JD00690
- Schepanski, K., Tegen, I., Todd, M. C., Heinold, B., Bönisch, G., Laurent, B., and Macke, A. (2009). Meteorological processes forcing Saharan dust emission inferred from MSG-SEVIRI observations of subdaily dust source activation and numerical models. *J. Geophys. Res.*, 114, D10201. https://doi.org/10.1029/2008JD010325
- Skamarock, W. C. et al. (2019). A Description of the Advanced Research WRF Model Version 4. NCAR. https://doi.org/10.5065/1dfh-6p97
- Smith, A., Lott, N., and Vose, R. (2011). The Integrated Surface Database: Recent developments and partnerships. *Bull. Amer. Meteor. Soc.*, 92(6), 704–708. https://doi.org/10.1175/2011BAMS3015.1
- United Nations, Department of Economic and Social Affairs, Population Division (2025). *World Urbanization Prospects 2025*. https://population.un.org/wup/
- Washington, R., and Todd, M. C. (2005). Atmospheric controls on mineral dust emission from the Bodélé Depression, Chad: the role of the low level jet. *Geophys. Res. Lett.*, 32(17), L17701. https://doi.org/10.1029/2005GL023597
- Washington, R., Todd, M. C., Engelstaedter, S., Mbainayel, S., and Mitchell, F. (2006). Dust and the low-level circulation over the Bodélé Depression, Chad: Observations from BoDEx 2005. *J. Geophys. Res.*, 111, D03201. https://doi.org/10.1029/2005JD006502
- WHO (2021). *WHO global air quality guidelines: particulate matter (PM2.5 and PM10), ozone, nitrogen dioxide, sulfur dioxide and carbon monoxide.* World Health Organization, Geneva. https://iris.who.int/handle/10665/345329
- Yarber, A. (2025). AirNow PM2.5 data [dataset]. Zenodo. https://doi.org/10.5281/zenodo.16455539
- Yarber, A. Y., and Jenkins, G. S. (2026). An evaluation of WRF-Chem's performance in simulating PM2.5 in West African cities. *J. Geophys. Res. Atmos.*, 131(7), e2025JD045007. https://doi.org/10.1029/2025JD045007
- Companion report: Mahamat Ali Ousmane (2026). *A dust emission scheme for Bodélé (Chad): right sources, wrong amount*. Zenodo. https://doi.org/10.5281/zenodo.25277627
