"""Fourchette observée v2 de la part désertique du PM2.5 à N'Djamena (BAM + METAR, sans modèle) — reconstruction du 15/12/2026.
Amendement APRÈS COUP (défaut B1 : les SYNOP, codées 10 km, masquaient les METAR). Règle réparée écrite AVANT ce calcul dans PLAN_SUITE.md
(15/12/2026 20h44) : visibilité = METAR seuls ; ww = toutes les dépêches ; jour valide ≥ 18 h BAM et ≥ 6 METAR de jour ; jour clair = pas de
ww 04–09/30–35 et visibilité METAR minimale de jour ≥ S ; S = plus grand entier donnant ≥ 3 jours clairs dans chaque mois nov.–mars
(choisi SANS PM) ; variantes S = 6, 7, 8 km. Le reste est identique à part_desertique_observee.py et borne_haute_observee.py (08/12).
Sorties : synthese/fourchette_observee_v2.txt ; synthese/fourchette_v2_jours_S{6,7,8}.csv (colonnes pm, desert_bas, desert_haut, ...).
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
WWM = "--ww-metar" in sys.argv          # variante de sensibilité : temps présent des METAR seuls (ajoutée le 15/12, après le calcul principal)
# 19/12/2026 (audit A) : les heures saturées du BAM-1020 sont GARDÉES par défaut (règle « metar ») ;
# --sans-sat reproduit la fourchette publiée le 15/12 (qc = 0 seul, 43–70 %), sorties suffixées _qc0.
SAT = None if "--sans-sat" in sys.argv else next((x.split("=")[1] for x in sys.argv if x.startswith("--sat=")), "tempete")
SATV = float(next((x.split("=")[1] for x in sys.argv if x.startswith("--sat-val=")), 985))  # valeur donnée aux heures saturées (985 = borne basse)
SUF = ("_wwmetar" if WWM else "") + ("_qc0" if SAT is None else "" if SAT == "tempete" else f"_sat{SAT}") + (f"_sat{SATV:.0f}" if SAT and SATV != 985 else "")

B = Path(__file__).resolve().parents[1]
FEN = {"F1": ("2021-01-06", "2021-01-19"), "F2": ("2021-03-18", "2021-03-31"), "F3": ("2021-12-19", "2022-01-01"), "F5": ("2022-12-09", "2022-12-22")}
STRICT = {6, 7, 8, 9, 30, 31, 32, 33, 34, 35}; LARGE = STRICT | {5}; BRUME = {4, 5} | STRICT
m = pd.concat([pd.read_csv(f, low_memory=False, usecols=lambda c: c in ("DATE", "VIS", "MW1", "MW2", "REPORT_TYPE"))
               for f in sorted((B / "donnees/isd/ndjamena_complet").glob("20*.csv"))])
m["t"] = pd.to_datetime(m.DATE); m = m.set_index("t").sort_index()
ww = lambda s: pd.to_numeric(s.astype(str).str.split(",").str[0], errors="coerce")
m["ww"] = ww(m.MW1); m["ww2"] = ww(m.MW2)
if WWM: m["ww"] = m.ww.where(m.REPORT_TYPE == "FM-15"); m["ww2"] = m.ww2.where(m.REPORT_TYPE == "FM-15")
v = pd.to_numeric(m.VIS.astype(str).str.split(",").str[0], errors="coerce") / 1000
m["vis_km"] = v.where((v < 999) & (m.REPORT_TYPE == "FM-15"))                      # METAR seuls
m.loc[m.vis_km >= 9.999, "vis_km"] = 10.0                                          # 9999 m = « ≥ 10 km »
m["vis_tous"] = v.where(v < 999)                                                    # METAR + SYNOP (contrôle des tempêtes ; le « 10 km » par défaut des SYNOP ne joue pas à ≤ 5 km)
H0, H1 = map(int, next((x.split("=")[1] for x in sys.argv if x.startswith("--jour=")), "6-18").split("-"))   # sensibilité (audit A-I1, 19/12) : --jour=5-17
if (H0, H1) != (6, 18): SUF += f"_jour{H0}-{H1}"
jour = m[(m.index.hour >= H0) & (m.index.hour <= H1)]
codes = lambda S: (jour.ww.isin(S) | jour.ww2.isin(S)).astype(int).resample("D").max().astype(bool)
pluie = jour.ww.between(40, 99) & ~jour.ww.isin(STRICT)
d = pd.DataFrame({"n_metar": jour.vis_km.resample("D").count(), "pous_strict": codes(STRICT), "pous_large": codes(LARGE), "brume": codes(BRUME),
                  "vis_min": jour.vis_km.resample("D").min(), "vis_basse": ((jour.vis_km <= 5) & ~pluie).astype(int).resample("D").max().astype(bool)})
a = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True)
if SAT:  # Heures marquées par le contrôle qualité, gardées pendant une tempête confirmée (règles fixées le 19/12/2026, APRÈS avoir vu les données) :
    # « tempete » (défaut, 19/12) : heure saturée (bit 1), pic isolé (bit 4) ou invalide officiel 2021 (bit 8), gardée si un
    #   METAR OU un SYNOP à ±1 h donne une visibilité ≤ 5 km (les 11 heures saturées sans METAR ont toutes un SYNOP à 0,6–4 km) ; « bloquée » seule (bit 2) exclue ;
    # « metar » : heures saturées seules, confirmées par un METAR (version de 16h20) ; « toutes » : toutes les heures saturées.
    sat = (a.qc & 1) > 0
    garde = ((a.qc & 13) > 0) if SAT == "tempete" else sat.copy()
    if SAT in ("metar", "tempete"):
        vm = (m.vis_km if SAT == "metar" else m.vis_tous).dropna(); tt = a.index.tz_convert(None)
        garde &= np.array([bool(x) and bool((vm[t - pd.Timedelta(hours=1):t + pd.Timedelta(hours=1)] <= 5).any()) for x, t in zip(garde, tt)])
    a.loc[sat & garde, "pm25"] = SATV; a = a[(a.qc == 0) | garde].pm25.tz_convert(None)
else: a = a[a.qc == 0].pm25.tz_convert(None)
d["pm"] = a.resample("D").mean(); d["n_pm"] = a.resample("D").count()
d = d[d.index.month.isin([11, 12, 1, 2, 3]) & (d.n_pm >= 18) & (d.n_metar >= 6)].copy()
# borne haute : moyenne et 10e centile du jour LOCAL (comme borne_haute_observee.py)
al = a.copy(); al.index = al.index + pd.Timedelta(hours=1); jl = al.resample("D")
st = pd.DataFrame({"pm_local": jl.mean(), "p10": jl.quantile(0.10)}); d = d.join(st)

# choix de S (sans PM) : plus grand entier avec ≥ 3 jours clairs dans chaque mois
L = [("VARIANTE ww = METAR seuls — " if WWM else "") + ("ANCIENNE (publiée 15/12) : heures saturées exclues — " if SAT is None else f"Heures marquées gardées en tempête (règle {SAT}, saturées à {SATV:.0f}) — ") + "Fourchette observée v2 (METAR seuls pour la visibilité) — règle réparée du 15/12/2026 20h44 (après coup)", f"jours valides : {len(d)}"]
choix = None
for S in range(10, 3, -1):
    n = (~d.brume & (d.vis_min >= S)).groupby(d.index.month).sum().reindex([11, 12, 1, 2, 3], fill_value=0)
    L.append(f"  S = {S} km : jours clairs par mois (nov, déc, janv, fév, mars) = {list(n.values)}")
    if choix is None and (n >= 3).all(): choix = S
L.append(f"→ S choisi par la règle : {choix} km")

def calc(S):
    g = d.copy(); g["clair"] = ~g.brume & (g.vis_min >= S); pous = g.pous_large | g.vis_basse
    base = []
    for t in g.index:
        c = g[g.clair & (abs((g.index - t).days) <= 15)].pm
        base.append(c.median() if len(c) >= 3 else g[g.clair & (g.index.month == t.month)].pm.median())
    g["local"] = base; g["desert_bas"] = np.where(pous, (g.pm - g.local).clip(lower=0), 0.0)
    g.loc[g.local.isna() & pous, "desert_bas"] = np.nan                                  # niveau local indéfini
    pl_j = (g.pm_local - g.p10)[g.clair]; pm_ = pl_j.groupby(pl_j.index.month).agg(["median", "count"]); sa = pl_j.median()
    pl = g.index.month.map(lambda mo: pm_.loc[mo, "median"] if mo in pm_.index and pm_.loc[mo, "count"] >= 3 else sa)
    g["plancher"] = pl.values; g["desert_haut"] = (g.pm_local - g.plancher).clip(lower=0)
    return g

R = {}
for S in (6, 7, 8):
    g = calc(S); R[S] = g; g.to_csv(B / f"synthese/fourchette_v2_jours_S{S}{SUF}.csv")
    bas = lambda x: 100 * x.desert_bas.sum() / x.pm.sum() if x.desert_bas.notna().all() else np.nan
    haut = lambda x: 100 * x.desert_haut.sum() / x.pm_local.sum()
    L.append(f"\n[S = {S} km{' — PRINCIPALE' if S == choix else ''}] jours clairs {int(g.clair.sum())} ; jours de poussière {int((g.pous_large | g.vis_basse).sum())} ;"
             f" niveau local indéfini {int(g.local.isna().sum())} jours ; plancher local médian (borne haute) {g.plancher.median():.0f} µg/m³")
    L.append(f"   saison sèche : {bas(g):.0f} – {haut(g):.0f} %")
    for s in range(2020, 2025):
        x = g[(g.index >= f"{s}-11-01") & (g.index <= f"{s + 1}-03-31")]
        if len(x): L.append(f"   saison {s}-{str(s + 1)[2:]} : {bas(x):.0f} – {haut(x):.0f} %  ({len(x)} jours)")
    L.append("   mois : " + " ; ".join(f"{lab} {bas(g[g.index.month == mo]):.0f}–{haut(g[g.index.month == mo]):.0f} %" for mo, lab in ((11, "nov"), (12, "déc"), (1, "janv"), (2, "fév"), (3, "mars"))))
    L.append("   fenêtres : " + " ; ".join(f"{n} {bas(g[a_:b_]):.0f}–{haut(g[a_:b_]):.0f} % ({len(g[a_:b_])} j, {int(g[a_:b_].clair.sum())} clairs)" for n, (a_, b_) in FEN.items()))
L.append("\nRappel v1 (SYNOP gardée, 10 km ; défaut B1) : saison 39–67 % ; F1 30–55 ; F2 55–80 ; F3 25–54 ; F5 19–57 %")
txt = "\n".join(L); print(txt); (B / f"synthese/fourchette_observee_v2{SUF}.txt").write_text(txt + "\n")
