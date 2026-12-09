# Batterie d'évaluation — 2022-23_propre_A300_veg (2022-12-09 → 2022-12-22)

Configuration : chem_opt=300, gas_drydep_opt=1, aer_ra_feedback=0, dust_veg=1

| Critère | Règle (fixée le 04/12/2026) | Valeur | Résultat |
|---|---|---|---|
| 1_processus | dépôt sec (DRYDEPVEL) > 0 sur terre, émission > 0, et si aer_ra_feedback=1 : épaisseur optique interne > 0 | dépôt médian 0.046 cm/s ; émission max 199 g/m² ; pas d'optique interne | RÉUSSI |
| 2_sources | contraste d'épaisseur optique Bodélé / Kanem de WRF à moins d'un facteur 2 de celui de MODIS (mêmes passages et pixels) | MODIS ×2.59, WRF ×1.72 (émission par m² Bodélé/Kanem ×3.22) | RÉUSSI |
| 3_gradient | baisse Bodélé → N'Djamena de WRF ≥ la moitié de celle de MODIS (épaisseur optique, mêmes passages) | MODIS ÷10.91, WRF ÷1.50 | **ÉCHEC** |
| 4_colonne_ville | WRF poussière / MODIS total au-dessus de N'Djamena entre 0,5 et 2 | ×3.14 | **ÉCHEC** |
| 5_sol | PM2.5 poussière WRF moyen ≤ PM2.5 mesuré total moyen (ambassade) | ×0.77 | RÉUSSI |
| 6_temps | corrélation journalière ≥ 0,6 et rapport WRF/mesure de l'après-midi ≤ 1,5 × rapport moyen | r = 0.68 ; après-midi / moyen = 1.38 | RÉUSSI |
| 7_meteo | biais de vent à 10 m < 1 m/s en valeur absolue (température : biais < 2 °C en valeur absolue, indicatif) | vent +0.28 m/s ; T2 +2.37 °C | RÉUSSI |

**Partage poussière / reste : NON calculé (au moins un critère échoue : chercher d’abord une erreur de configuration)**
