"""Critère 8 « pas de compensation entre périodes » — ajouté le 08/12/2026, en complément de la batterie v1 (inchangée).
Pourquoi : la fenêtre 2 réussit les 7 critères en moyenne alors que WRF a 7 % de la mesure avant la tempête et ×1,23 pendant.
Écrit APRÈS avoir vu F1, F2, F3, F5 (ce critère ne les « valide » donc pas), mais AVANT toute simulation corrigée ; il ne crée
aucun seuil nouveau : il applique les seuils des critères 4 et 5 séparément à deux moitiés de la fenêtre.
Règle :
  - jours de la fenêtre classés par PM2.5 MESURÉ journalier (ambassade) : « fond » = moitié la plus basse (≤ médiane),
    « épisodes » = moitié la plus haute (définition par l'observation seule, indépendante de WRF) ;
  - dans CHAQUE moitié : (a) PM2.5 poussière WRF moyen ≤ PM2.5 mesuré moyen (seuil du critère 5) ;
    (b) AOD poussière WRF / AOD totale MODIS au-dessus de N'Djamena entre 0,5 et 2 (seuil du critère 4), s'il y a ≥ 3 passages MODIS
        dans la moitié ; sinon (b) « non évaluable », noté, et seul (a) compte ;
  - critère 8 réussi seulement si les deux moitiés réussissent. Le partage n'est autorisé que si les critères 1 à 8 passent.
  critere_periodes.py DOSSIER_RUN NOM_ANALYSE DEBUT FIN   ->  DOSSIER_RUN/critere8.md
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyse_fenetre as af

run, nom, deb, fin = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
h = pd.read_csv(run / f"analyse_{nom}.csv", index_col=0, parse_dates=True)
j = h[["obs_pm25", "wrf_pm25_pous"]].dropna().resample("D").mean().dropna()
med = j.obs_pm25.median(); moities = {"fond (jours ≤ médiane mesurée)": j[j.obs_pm25 <= med], "épisodes (jours > médiane)": j[j.obs_pm25 > med]}
md = af.modis(run, pd.date_range(deb, fin, freq="D")); md = md[md.zone == "ndjamena"]
md["jour"] = md.t.dt.tz_convert(None).dt.normalize() if md.t.dt.tz is not None else md.t.dt.normalize()
L = [f"# Critère 8 (08/12/2026) — {nom} ({deb} → {fin})", "", f"Médiane du PM2.5 mesuré journalier : {med:.0f} µg/m³", "",
     "| Moitié | jours | mesuré | WRF poussière | (a) sol ≤ 1 | passages MODIS | (b) colonne 0,5–2 | Résultat |", "|---|---|---|---|---|---|---|---|"]
ok_total = True
for lab, g in moities.items():
    ra = g.wrf_pm25_pous.mean() / g.obs_pm25.mean(); a_ok = ra <= 1
    jours = set(pd.to_datetime(g.index).tz_localize(None).normalize()) if g.index.tz is not None else set(g.index.normalize())
    m = md[md.jour.isin(jours)]
    if len(m) >= 3:
        rb = m.wrf.mean() / m.modis.mean(); b_ok = 0.5 <= rb <= 2; btxt = f"×{rb:.2f} {'oui' if b_ok else 'non'}"
    else:
        b_ok, btxt = True, "non évaluable"
    ok = a_ok and b_ok; ok_total &= ok
    L.append(f"| {lab} | {len(g)} | {g.obs_pm25.mean():.0f} | {g.wrf_pm25_pous.mean():.0f} | ×{ra:.2f} {'oui' if a_ok else 'non'} | {len(m)} | {btxt} | {'RÉUSSI' if ok else '**ÉCHEC**'} |")
L += ["", f"**Critère 8 : {'RÉUSSI' if ok_total else 'ÉCHEC'}**"]
(run / "critere8.md").write_text("\n".join(L) + "\n"); print("\n".join(L))
