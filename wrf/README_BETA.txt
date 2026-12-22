Change to WRF-Chem 4.7.1 used for the final configuration (v3) — a single line: beta_sans_argile.patch

chem/module_gocart_dust_afwa.F, line 595 (sandblasting efficiency β of the AFWA dust scheme, dust_opt=3):
  original code: beta=10**(13.6*massfrac(1)-6.0)   clay as a mass fraction, β capped (clay ≥ 0.20);
                 usual form of Marticorena & Bergametti (1995), written with clay in percent
                 (same form in CTSM: 13.4 × clay mass fraction, limited to 0.20).
  modified:      beta=10**(0.134*massfrac(1)-6.0)  form written in the text of LeGrand et al. (2019, GMD 12, 131, sect. 3.2),
                 clay as a fraction → β almost constant (1.00 to 1.06e-6 for 0–20 % clay).

This is NOT a fix of a code error: it is a modelling choice that removes clay from β.
Clay still acts on saltation and on the moisture threshold.
Reason: with the clay map shipped with WRF (FAO, 0–30 cm), an area north of Faya-Largeau (17.8–20° N, 17–21° E) emitted 3 to 5 times more dust per km²
than the Bodélé area (16–17.8° N, 16.5–19° E) (mean β 14 times larger), contrary to MODIS and SEVIRI, and another global map (SoilGrids 2.0) differs
by a factor of 3 over Bodélé. Total emission drops sharply → dust_alpha rescaled (report, section 5.4).

namelist.input.F2_v3 carries dust_alpha = 368.7, the value used in the run. The results of the report are rescaled afterwards to 343.5 (synthese/alpha_final_kok.txt):
the dust does not act on the weather, so concentrations are proportional to dust_alpha.
namelist.input.F2_v3_rappel_ERA5 is the nudging test (report, section 6.4).
