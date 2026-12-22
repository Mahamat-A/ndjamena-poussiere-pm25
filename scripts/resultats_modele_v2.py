"""Rapport v2.0 : résultats du modèle AFWA recalculés avec l'optique corrigée et les observations corrigées (22/12/2026).
  - PM2.5 désertique WRF = f x rho.DUST_1 (maille d02 de l'ambassade, 1er niveau ; f = 0,57 / 0,72 / 0,86, distribution de Kok 2011 et facteur de forme 1,0 / 1,2 / 1,4) ; v3 (alpha d'essai 368,705) ramenée à alpha = 343,45
    (synthese/alpha_final_kok.txt : recalage sur MODIS, optique de Kok, N'Djamena exclue) ;
  - observation : BAM, mêmes heures gardées que fourchette_observee_v3.py ; mêmes heures pour le modèle et la mesure ; bornes : fourchette_v3_jours.csv.
Sortie : synthese/resultats_modele_v2.txt, synthese/serie_f2_v3.csv (série horaire déposée). Not in the repository: WRF-Chem outputs (wrfout_d02)."""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
B = Path(__file__).resolve().parents[1]; ND = (12.1348, 15.0557); F = (0.57, 0.72, 0.86); H = pd.Timedelta(hours=1); L = []
def dust1(run):
    R = []
    for f in sorted(glob.glob(str(B / run / "wrfout_d02_*"))):
        with netCDF4.Dataset(f) as d:
            la, lo = d["XLAT"][0], d["XLONG"][0]; j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape)
            for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                p = d["P"][k, 0, j, i] + d["PB"][k, 0, j, i]; T = (d["T"][k, 0, j, i] + 300) * (p / 1e5) ** 0.2857
                R.append((pd.Timestamp(t.replace("_", " ")), float(d["DUST_1"][k, 0, j, i] * p / (287.0 * T * (1 + 0.61 * d["QVAPOR"][k, 0, j, i])))))
    return pd.DataFrame(R, columns=["t", "d"]).drop_duplicates("t").set_index("t").d
a = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True); a = a[~a.index.duplicated()]; a.index = a.index.tz_convert(None)
m = pd.concat([pd.read_csv(f, low_memory=False, usecols=["DATE", "VIS"]) for f in sorted((B / "donnees/isd/ndjamena_complet").glob("20*.csv"))])
v = pd.to_numeric(m.VIS.astype(str).str.split(",").str[0], errors="coerce") / 1000; vis = pd.Series(v.values, index=pd.to_datetime(m.DATE)).sort_index(); vis = vis[vis < 999]
g = np.array([(q == 0) or bool((q & 13) > 0 and (vis[t - H:t + H] <= 5).any()) for t, q in zip(a.index, a.qc)]); obs = a[g].pm25; obs0 = a[a.qc == 0].pm25
J = pd.read_csv(B / "synthese/fourchette_v3_jours.csv", index_col=0, parse_dates=True)
W = [("F1", "runs_v2/2020-21_propre/wrf", "2021-01-06", "2021-01-19"), ("F2", "runs_v2/2020-21_poussiere/wrf", "2021-03-18", "2021-03-31"),
     ("F3", "runs_v2/2021-22_propre/wrf", "2021-12-19", "2022-01-01"), ("F5", "tests/2022-23_propre_A300_veg/wrf", "2022-12-09", "2022-12-22")]
L.append("1) Configuration v2 (avant correction des sources) : part désertique WRF, mêmes heures que la mesure")
for n, r, d0, d1 in W:
    s = pd.concat([dust1(r), obs], axis=1, keys=["w", "o"])[d0:d1].dropna(); s0 = pd.concat([dust1(r), obs0], axis=1, keys=["w", "o"])[d0:d1].dropna(); x = J[d0:d1]
    lo, hi = 100 * x.desert_bas.sum() / x.pm.sum(), 100 * x.desert_haut.sum() / x.pm.sum(); w = [100 * f * s.w.sum() / s.o.sum() for f in F]; w0 = [100 * f * s0.w.sum() / s0.o.sum() for f in F]
    q = s[s.index.normalize().isin(J.index)]; wq = [100 * f * q.w.sum() / q.o.sum() for f in F]   # jours valides de la fourchette seulement
    L.append(f"   {n} : " + " / ".join(f"{y:.0f}" for y in w) + f" % (qc = 0 : " + " / ".join(f"{y:.0f}" for y in w0) + f") ; observé {lo:.0f}-{hi:.0f} % ; {len(s)} h ; {'recoupe' if w[2] >= lo and w[0] <= hi else 'ne recoupe pas'} ; valid days only : " + " / ".join(f"{y:.0f}" for y in wq) + f" % ({len(q)} h, {'recoupe' if wq[2] >= lo and wq[0] <= hi else 'ne recoupe pas'})")
al = float((B / "synthese/alpha_final_kok.txt").read_text().split()[0]); v3 = dust1("runs_v3/2020-21_poussiere/wrf") * al / 368.705; v2 = dust1("runs_v2/2020-21_poussiere/wrf")
D0, D1 = "2021-03-18", "2021-03-31"; S = pd.DataFrame({"pm25_mesure": obs, "poussiere_v2": 0.72 * v2, "poussiere_v3": 0.72 * v3})[D0:D1]; S.round(2).to_csv(B / "synthese/serie_f2_v3.csv", index_label="heure_utc")
import importlib.util; sp = importlib.util.spec_from_file_location("f3", B / "scripts/fourchette_observee_v3.py"); Q = importlib.util.module_from_spec(sp); sp.loader.exec_module(Q)
dq = Q.jours(False); mi = Q.indice(9, 16); y = pd.DataFrame({"pm": dq.pm, "b": Q.basse(dq, mi)[2], "h": Q.haute(dq, Q.clair(6, 18, 6))[2], "p": Q.basse(dq, mi)[0]})[D0:D1]
s0 = pd.concat([S.poussiere_v2 / 0.72, S.poussiere_v3 / 0.72, obs0], axis=1, keys=["v2", "v3", "o"])[D0:D1].dropna(); s0 = s0[s0.index.normalize().isin(y.index)]; j0 = s0.resample("D").mean().reindex(y.index)
L.append(f"   F2 without the flagged storm hours : {len(y)} days with 18 hours, {int(y.p.sum())} with dust ; observed {100 * y.b.sum() / y.pm.sum():.0f}-{100 * y.h.sum() / y.pm.sum():.0f} % ; " + " ; ".join(f"{c} " + " / ".join(f"{100 * f * s0[c].sum() / s0.o.sum():.0f}" for f in F) + " %" for c in ("v2", "v3")))
L.append("   same, v3 (f = 0.72) on the dust days : " + ", ".join(f"{t:%d/%m} {0.72 * j0.v3[t]:.0f} (observed {y.b[t]:.0f}-{y.h[t]:.0f})" for t in y.index[y.p]))
q0 = j0.o <= j0.o.median(); L.append("   same, criterion 8, PM2.5 part : " + " ; ".join(f"{c} lowest half {0.72 * j0[c][q0].mean() / j0.o[q0].mean():.2f}, highest half {0.72 * j0[c][~q0].mean() / j0.o[~q0].mean():.2f}" for c in ("v2", "v3")))
s = S.dropna(); x = J[D0:D1]; j = s.resample("D").mean().join(x[["pm", "desert_bas", "desert_haut"]]); r = [100 * f / 0.72 * s.poussiere_v3.sum() / s.pm25_mesure.sum() for f in F]
L += ["", f"2) Configuration v3, F2, alpha = {al:.1f} : poussière {s.poussiere_v3.mean():.0f} / mesure {s.pm25_mesure.mean():.0f} µg/m³ = " + " / ".join(f"{y:.0f}" for y in r) + f" % ({len(s)} h)", j.round(0).astype(int).to_string()]
pou = x.poussiere.reindex(j.index).astype(bool); av = (j.index >= "2021-03-18") & (j.index <= "2021-03-23"); te = (j.index >= "2021-03-24") & (j.index <= "2021-03-30")
L.append("   jours de poussière (observés à la mi-journée) : " + ", ".join(f"{t:%d/%m}" for t in j.index[pou]))
for n, z in (("avant la tempête 18-23/03, tous", av), ("avant la tempête, jours de poussière", av & pou), ("avant la tempête, autres jours", av & ~pou), ("tempête 24-30/03", te)):
    y = j[z]; L.append(f"   {n} : {len(y)} jours ; mesure {y.pm25_mesure.mean():.0f} ; v3 {y.poussiere_v3.mean():.0f} (jours {y.poussiere_v3.min():.0f}-{y.poussiere_v3.max():.0f}) ; v2 {y.poussiere_v2.mean():.0f} ; observé {y.desert_bas.mean():.0f}-{y.desert_haut.mean():.0f} µg/m³")
ded = lambda c: int(((j[c] >= j.desert_bas) & (j[c] <= j.desert_haut)).sum()); mil = (j.desert_bas + j.desert_haut) / 2
L.append("   jours dans la fourchette (v3) : " + ", ".join(f"{t:%d/%m}" for t in j.index[(j.poussiere_v3 >= j.desert_bas) & (j.poussiere_v3 <= j.desert_haut)]))
L.append(f"   jours dans la fourchette : v3 {ded('poussiere_v3')}/{len(j)}, v2 {ded('poussiere_v2')}/{len(j)} ; corrélation journalière avec la mesure : v3 {j.poussiere_v3.corr(j.pm25_mesure):.2f}, v2 {j.poussiere_v2.corr(j.pm25_mesure):.2f} ; avec le milieu de la fourchette : v3 {j.poussiere_v3.corr(mil):.2f}")
e = S.poussiere_v3["2021-03-24 18:00":"2021-03-31 06:00"]; n_ = e[(e.index.hour >= 18) | (e.index.hour <= 6)]; mx = n_.groupby((n_.index - 12 * H).normalize()).max()
L.append("   pics de nuit (18-06 UTC) : " + ", ".join(f"{t:%d/%m} {y:.0f}" for t, y in mx.items()) + " µg/m³"); sup = s["2021-03-24":"2021-03-30"]; L.append(f"   heures d'épisode où la poussière simulée dépasse le PM2.5 total mesuré : {100 * (sup.poussiere_v3 > sup.pm25_mesure).mean():.0f} %")
loc = s.index + H; am = (loc.hour >= 14) & (loc.hour <= 16); nu = (loc.hour >= 22) | (loc.hour <= 5)
L.append(f"   rapport modèle / mesure pendant les épisodes : nuit {sup.poussiere_v3[[t.hour >= 21 or t.hour <= 4 for t in sup.index]].mean() / sup.pm25_mesure[[t.hour >= 21 or t.hour <= 4 for t in sup.index]].mean():.2f}, après-midi {sup.poussiere_v3[[13 <= t.hour <= 15 for t in sup.index]].mean() / sup.pm25_mesure[[13 <= t.hour <= 15 for t in sup.index]].mean():.2f}")
def debut(z, seuil): y = z["2021-03-23 12:00":"2021-03-26 00:00"].rolling(3, min_periods=2).mean(); y = y[y >= seuil]; return y.index[0] if len(y) else None
tb = debut(S.pm25_mesure, 300)
for sl in (100, 200, 300): t = debut(S.poussiere_v3, sl); L.append(f"   début de l'épisode du 24/03 : BAM > 300 le {tb:%d/%m %Hh} ; v3 > {sl} le {t:%d/%m %Hh} (+{(t - tb) / H:.0f} h)")
txt = "\n".join(L); print(txt); (B / "synthese/resultats_modele_v2.txt").write_text(txt + "\n")
