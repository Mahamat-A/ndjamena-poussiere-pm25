"""Bilan du test « vent rappelé vers ERA5 » (nudging) sur F2 — règle écrite le 09/12/2026 à 01h30, AVANT le calcul.
Question : la dérive de la circulation de WRF (écart vectoriel 925 hPa à ERA5 de 5–7 m/s dès le 2e jour) explique-t-elle
le panache mal placé, l'épisode du 24/03 en retard et la compensation (jours de brume trop bas, épisodes trop forts) ?
Une seule différence avec la v3 : nudging du vent (u, v) vers ERA5 au-dessus de la couche limite, d01 et d02 (guv = 3e-4) ;
température et humidité libres ; même α (α_final du recalage) ; même carte des sources, même β, même humidité du sol.
La v3 sans nudging (calculée à α_essai) est ramenée à α_final par simple proportion (traceur passif, sans rétroaction).

Données : poussière PM2.5 aérodynamique centrale (0,72 × DUST_1 × ρ, maille de N'Djamena, d02, horaire) ;
fourchette désertique observée par jour (part_desertique_observee_jours.csv : borne basse ; borne_haute_observee_jours.csv : borne haute) ;
PM2.5 mesuré (BAM). Jours 18–31/03/2021 ayant une fourchette observée.

Mesures :
  M0 (contrôle de processus, pas de réussite) : écart vectoriel 925 hPa WRF–ERA5 sur 12–19 N × 14–20,5 E, jours ≥ 3, ≤ 3 m/s ;
  M1 nombre de jours où la moyenne journalière WRF tombe dans la fourchette observée [basse, haute] ;
  M2 corrélation journalière entre WRF et le milieu de la fourchette ;
  M3 pas de compensation : jours classés par PM2.5 MESURÉ (moitié ≤ médiane = « fond », > médiane = « épisodes ») ;
     dans CHAQUE moitié, la moyenne WRF doit tomber dans [moyenne des bornes basses, moyenne des bornes hautes] ;
  M4 début de l'épisode du 24/03 : première heure à partir du 23/03 12 UTC où la moyenne glissante sur 3 h dépasse
     300 µg/m³ pour le BAM (total) et 200 µg/m³ pour WRF (poussière seule ; ≈ 300 moins un niveau local d'environ 100) ; écart en heures.
Verdict :
  RÉUSSI  si M3 réussi dans les deux moitiés ET |M4| ≤ 6 h ET M2 ≥ 0,7 ;
  PARTIEL si non réussi mais au moins deux améliorations nettes par rapport à la v3 : M1 +2 jours ou plus,
          M2 +0,10 ou plus, |M4| réduit d'au moins 6 h ;
  ÉCHEC   sinon.
Quel que soit le verdict : aucune autre simulation ; on écrit.
Correction du 09/12 à 10h55 (avant le résultat du nudging, appliquée aux deux simulations) : les moyennes journalières WRF
sont prises sur les seules heures où le BAM a mesuré, comme la fourchette observée (sinon un pic WRF de nuit sans mesure,
p. ex. le 31/03, compte dans WRF et pas dans l'observé).
  bilan_nudging.py  ->  synthese/bilan_nudging.md, synthese/fig_bilan_nudging.png
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]; ND = (12.1348, 15.0557); F = 0.72
V3, NG = B / "runs_v3/2020-21_poussiere/wrf", B / "runs_v3/2020-21_poussiere/wrf_nudging"
A_ESSAI = float((B / "synthese/alpha_essai.txt").read_text().split()[0])
A_FINAL = float((B / "synthese/alpha_final.txt").read_text().split()[0])


def serie(run):
    rows = []
    for f in sorted(glob.glob(str(run / "wrfout_d02_*"))):
        try: d = netCDF4.Dataset(f)
        except OSError: continue
        with d:
            la, lo = d["XLAT"][0], d["XLONG"][0]; j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape)
            for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                P = d["P"][k, 0, j, i] + d["PB"][k, 0, j, i]; T = (d["T"][k, 0, j, i] + 300) * (P / 1e5) ** 0.2857
                rho = P / (287.0 * T * (1 + 0.61 * d["QVAPOR"][k, 0, j, i]))
                rows.append({"t": pd.Timestamp(t.replace("_", " "), tz="UTC"), "pm": F * float(d["DUST_1"][k, 0, j, i] * rho)})
    return pd.DataFrame(rows).drop_duplicates("t").set_index("t").pm


def derive(run):
    """M0 : écart vectoriel 925 hPa WRF–ERA5 (met_em) sur la zone source + trajet, jours de simulation ≥ 3."""
    import importlib.util, sys
    spec = importlib.util.spec_from_file_location("em", B / "scripts/eval_meteo_era5.py")
    src = (B / "scripts/eval_meteo_era5.py").read_text().split("\nL = [")[0]          # fonctions seulement
    ns = {"__file__": str(B / "scripts/eval_meteo_era5.py")}; exec(compile(src, "eval_meteo_era5", "exec"), ns)
    R, LA, LO, *_ = ns["lire"]((B / "runs_v3/2020-21_poussiere/met_em", run, "2021-03-18", "2021-03-31"))
    m = (LA >= 12.0) & (LA <= 19.0) & (LO >= 14.0) & (LO <= 20.5)
    d = [np.sqrt(np.nanmean((r[2]["925 hPa"][0][m] - r[3]["925 hPa"][0][m]) ** 2 + (r[2]["925 hPa"][1][m] - r[3]["925 hPa"][1][m]) ** 2))
         for r in R if r[1] >= 3]
    return float(np.mean(d))


def debut_episode(s, seuil):
    x = s.loc["2021-03-23 12:00":"2021-03-26 00:00"].rolling(3, min_periods=2).mean()
    t = x[x >= seuil]
    return t.index[0] if len(t) else None


bas = pd.read_csv(B / "synthese/part_desertique_observee_jours.csv", index_col=0, parse_dates=True).desert_large
haut = pd.read_csv(B / "synthese/borne_haute_observee_jours.csv", index_col=0, parse_dates=True).desert_haut
pm = pd.read_csv(B / "synthese/borne_haute_observee_jours.csv", index_col=0, parse_dates=True).pm
h = pd.read_csv(B / "runs_v2/2020-21_poussiere/wrf/analyse_2020-21_poussiere.csv", index_col=0, parse_dates=True).obs_pm25
h.index = h.index.tz_localize("UTC") if h.index.tz is None else h.index
jours = pd.date_range("2021-03-18", "2021-03-31", freq="D")
obs = pd.DataFrame({"bas": bas, "haut": haut, "pm": pm}).reindex(jours).dropna()
obs["mil"] = (obs.bas + obs.haut) / 2

res, series = {}, {}
for nom, run, fac in (("v3 sans nudging", V3, A_FINAL / A_ESSAI), ("v3 avec nudging", NG, 1.0)):
    s = serie(run) * fac; series[nom] = s
    sm = s.where(h.reindex(s.index).notna())          # mêmes heures que le BAM (correction du 09/12 10h55, avant le résultat)
    jw = sm.groupby(sm.index.tz_convert(None).normalize()).mean().reindex(obs.index)
    o = obs.assign(wrf=jw).dropna()
    dedans = ((o.wrf >= o.bas) & (o.wrf <= o.haut))
    med = o.pm.median(); moit = {"fond": o[o.pm <= med], "épisodes": o[o.pm > med]}
    m3 = {k: (g.wrf.mean(), g.bas.mean(), g.haut.mean(), g.bas.mean() <= g.wrf.mean() <= g.haut.mean()) for k, g in moit.items()}
    tb, tw = debut_episode(h, 300), debut_episode(s, 200)
    m4 = (tw - tb).total_seconds() / 3600 if (tb is not None and tw is not None) else np.nan
    res[nom] = {"M0": derive(run), "M1": int(dedans.sum()), "n": len(o), "M2": o.wrf.corr(o.mil), "M3": m3, "M4": m4, "o": o}

a, b = res["v3 sans nudging"], res["v3 avec nudging"]
ok3 = all(v[3] for v in b["M3"].values())
if ok3 and abs(b["M4"]) <= 6 and b["M2"] >= 0.7:
    verdict = "RÉUSSI"
else:
    amel = [b["M1"] - a["M1"] >= 2, b["M2"] - a["M2"] >= 0.10,
            (not np.isnan(a["M4"]) and not np.isnan(b["M4"]) and abs(a["M4"]) - abs(b["M4"]) >= 6)]
    verdict = "PARTIEL" if sum(amel) >= 2 else "ÉCHEC"

L = ["# Test du vent rappelé vers ERA5 (nudging) sur F2 — bilan selon la règle écrite le 09/12/2026 à 01h30", "",
     f"α_final = {A_FINAL:.4g} (v3 sans nudging ramenée de α_essai = {A_ESSAI:.4g} par proportion)", "",
     "| Mesure | v3 sans nudging | v3 avec nudging |", "|---|---|---|",
     f"| M0 écart vectoriel 925 hPa à ERA5 (m/s, jours ≥ 3) | {a['M0']:.1f} | {b['M0']:.1f} {'(nudging actif)' if b['M0'] <= 3 else '(**nudging inefficace ?**)'} |",
     f"| M1 jours dans la fourchette observée | {a['M1']} / {a['n']} | {b['M1']} / {b['n']} |",
     f"| M2 corrélation journalière avec le milieu de la fourchette | {a['M2']:.2f} | {b['M2']:.2f} |"]
for k in ("fond", "épisodes"):
    va, vb = a["M3"][k], b["M3"][k]
    L.append(f"| M3 {k} : WRF moyen (observé {va[1]:.0f}–{va[2]:.0f} µg/m³) | {va[0]:.0f} {'✓' if va[3] else '✗'} | {vb[0]:.0f} {'✓' if vb[3] else '✗'} |")
L.append(f"| M4 début de l'épisode du 24/03 : WRF − BAM (h) | {a['M4']:+.0f} | {b['M4']:+.0f} |")
L += ["", f"**Verdict : {verdict}.** Quel que soit le verdict, aucune autre simulation (règle du 09/12)."]
txt = "\n".join(L); print(txt); (B / "synthese/bilan_nudging.md").write_text(txt + "\n")

EN = {"v3 sans nudging": "v3 without nudging", "v3 avec nudging": "v3 with nudging", "RÉUSSI": "SUCCESS", "PARTIEL": "PARTIAL", "ÉCHEC": "FAILURE"}   # textes de la figure en anglais
fig, ax = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
o = b["o"]
ax[0].plot(h.loc["2021-03-18":"2021-04-01"].index, h.loc["2021-03-18":"2021-04-01"], color="0.55", lw=1, label="BAM (total measured PM2.5)")
for (nom, s), c in zip(series.items(), ("#d08c2a", "#1f5fa8")):
    s = s.loc["2021-03-18":"2021-04-01"]; ax[0].plot(s.index, s, color=c, lw=1.4, label=f"WRF {EN[nom]} (dust PM2.5, final α)")
ax[0].set_ylabel("µg/m³ (hourly)"); ax[0].legend(fontsize=8, loc="upper left", frameon=False)
ax[0].set_title(f"F2 (March 2021), N'Djamena: winds nudged towards ERA5 — verdict {EN[verdict]}")
X = lambda d: pd.to_datetime(d.index).tz_localize("UTC") + pd.Timedelta(hours=12)
ax[1].fill_between(X(obs), obs.bas, obs.haut, color="0.85", step="mid", label="observed desert range")
for (nom, r_), c, dx in zip(res.items(), ("#d08c2a", "#1f5fa8"), (-3, 3)):
    ax[1].plot(X(r_["o"]) + pd.Timedelta(hours=dx), r_["o"].wrf, "o", color=c, ms=6, label=EN[nom])
ax[1].set_ylabel("daily mean (µg/m³)"); ax[1].legend(fontsize=8, loc="upper left", frameon=False)
for a_ in ax: a_.spines[["top", "right"]].set_visible(False)
out = B / "synthese/fig_bilan_nudging.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
