# Test du vent rappelé vers ERA5 (nudging) sur F2 — bilan selon la règle écrite le 09/12/2026 à 01h30

α_final = 239.8 (v3 sans nudging ramenée de α_essai = 368.7 par proportion)

| Mesure | v3 sans nudging | v3 avec nudging |
|---|---|---|
| M0 écart vectoriel 925 hPa à ERA5 (m/s, jours ≥ 3) | 5.5 | 3.0 (nudging actif) |
| M1 jours dans la fourchette observée | 6 / 12 | 5 / 12 |
| M2 corrélation journalière avec le milieu de la fourchette | 0.70 | 0.69 |
| M3 fond : WRF moyen (observé 22–85 µg/m³) | 13 ✗ | 19 ✗ |
| M3 épisodes : WRF moyen (observé 217–263 µg/m³) | 227 ✓ | 191 ✗ |
| M4 début de l'épisode du 24/03 : WRF − BAM (h) | +17 | +19 |

**Verdict : ÉCHEC.** Quel que soit le verdict, aucune autre simulation (règle du 09/12).
