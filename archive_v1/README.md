# Superseded files: do not use these numbers

Scripts and results of versions 1.0.0 to 1.0.2, and of a first draft of version 2.0.0, kept only to show how the results changed.

- `scripts/fourchette_observee_v2.py` and `synthese/fourchette_*v2*`: range 46–71 %. Days were called dust days from morning or evening reports alone, and the clock of the monitor was wrong for half of the hours.
- `synthese/diag_colonne_sol.*`, `diag_trajet.txt`, `diag_bords_cams.txt`: model AODs about 1.45 times too high (old optics).
- `synthese/test_fumees.txt`: smoke in November, with the old definition of dust days (now `scripts/fumees_novembre.py`).
- `synthese/fiches/`: criteria computed with the old optics and a geometric PM2.5 cut-off (now `synthese/criteres_rapport_v2.txt`).
- `synthese/alpha_final.txt`: `dust_alpha` = 239.8, before the correction of the optics.
- `scripts/mesures/fusion_finale_v1.0.2.py`: hourly series with the wrong clock.
