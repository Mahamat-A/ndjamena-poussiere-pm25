# Batterie d'évaluation — 2021-22_propre (2021-12-19 → 2022-01-01)

Configuration : chem_opt=300, gas_drydep_opt=1, aer_ra_feedback=0, dust_veg=1

| Critère | Règle (fixée le 04/12/2026) | Valeur | Résultat |
|---|---|---|---|
| 1_processus | dépôt sec (DRYDEPVEL) > 0 sur terre, émission > 0, et si aer_ra_feedback=1 : épaisseur optique interne > 0 | dépôt médian 0.053 cm/s ; émission max 317 g/m² ; pas d'optique interne | RÉUSSI |
| 2_sources | contraste d'épaisseur optique Bodélé / Kanem de WRF à moins d'un facteur 2 de celui de MODIS (mêmes passages et pixels) | MODIS ×2.54, WRF ×1.85 (émission par m² Bodélé/Kanem ×2.40) | RÉUSSI |
| 3_gradient | baisse Bodélé → N'Djamena de WRF ≥ la moitié de celle de MODIS (épaisseur optique, mêmes passages) | MODIS ÷6.03, WRF ÷1.36 | **ÉCHEC** |
| 4_colonne_ville | WRF poussière / MODIS total au-dessus de N'Djamena entre 0,5 et 2 | ×1.96 | RÉUSSI |
| 5_sol | PM2.5 poussière WRF moyen ≤ PM2.5 mesuré total moyen (ambassade) | ×1.64 | **ÉCHEC** |
| 6_temps | corrélation journalière ≥ 0,6 et rapport WRF/mesure de l'après-midi ≤ 1,5 × rapport moyen | r = 0.85 ; après-midi / moyen = 1.16 | RÉUSSI |
| 7_meteo | biais de vent à 10 m < 1 m/s en valeur absolue (température : biais < 2 °C en valeur absolue, indicatif) | vent -0.34 m/s ; T2 +1.25 °C | RÉUSSI |

**Partage poussière / reste : NON calculé (au moins un critère échoue : chercher d’abord une erreur de configuration)**
