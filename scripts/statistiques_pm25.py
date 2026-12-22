"""Statistiques générales du PM2.5 de l'ambassade (N'Djamena) et comparaison avec CAMS EAC4, écrites dans un fichier (audit C-B3, 19/12/2026 :
ces chiffres n'étaient produits par aucun script déposé). Deux versions :
  - « qc0 » : méthode publiée en v1.0.0 (heures qc = 0 seules) ;
  - « tempete » (référence depuis le 19/12/2026) : qc = 0, plus les heures marquées saturées (bit 1, valeur 985 = borne basse), pic isolé (bit 4) ou
    invalide officiel 2021 (bit 8), gardées si un METAR ou un SYNOP à ±1 h donne une visibilité ≤ 5 km (même règle que fourchette_observee_v3.py).
Entrées : donnees/ambassade_pm25_finale.csv (fusion, horloge corrigée le 22/12), donnees/isd/ndjamena_complet/*.csv, donnees/cams_point/cams_eac4_ndjamena_*.nc
(point le plus proche de 12,1 N 15,0 E, comme analyse_finale.py). Sortie : synthese/statistiques_pm25.txt
Not in the repository: the CAMS EAC4 point files (Copernicus; size). Without them, only the PM2.5 statistics are written, to synthese/statistiques_pm25_sans_cams.txt."""
import glob
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr

B = Path(__file__).resolve().parents[1]
a = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True)
a = a[~a.index.duplicated()]
m = pd.concat([pd.read_csv(f, low_memory=False, usecols=lambda c: c in ("DATE", "VIS"))
               for f in sorted((B / "donnees/isd/ndjamena_complet").glob("20*.csv"))])
v = pd.to_numeric(m.VIS.astype(str).str.split(",").str[0], errors="coerce") / 1000
vis = pd.Series(v.values, index=pd.to_datetime(m.DATE)).sort_index(); vis = vis[vis < 999]
tt = a.index.tz_convert(None)
marq = ((a.qc & 13) > 0).values
conf = np.array([bool(x) and bool((vis[t - pd.Timedelta(hours=1):t + pd.Timedelta(hours=1)] <= 5).any()) for x, t in zip(marq, tt)])
S = {"qc0": a[a.qc == 0].pm25, "tempete": a[(a.qc == 0).values | conf].pm25}

fc = sorted(glob.glob(str(B / "donnees/cams_point/cams_eac4_ndjamena_20??.nc"))); cams = None
if fc:
    c = pd.concat(xr.open_dataset(x).sel(latitude=12.1, longitude=15.0, method="nearest").to_dataframe() for x in fc)
    c.index = pd.DatetimeIndex(c.index).tz_localize("UTC"); cams = (c["pm2p5"] * 1e9); cams = cams[~cams.index.duplicated()]

L = [f"Heures marquées gardées en tempête : {int(conf.sum())} (dont saturées {int((conf & ((a.qc & 1) > 0).values).sum())}) sur {int(marq.sum())} marquées", ""]
for nom, x in S.items():
    mo = x.groupby(x.index.month).mean(); n = x.resample("D").count(); d = x.resample("D").mean()[n >= 18]
    sec, plu = x[x.index.month.isin([11, 12, 1, 2, 3, 4])], x[x.index.month.isin([6, 7, 8, 9])]
    L += [f"[{nom}] {len(x)} heures ; jours ≥ 18 h : {len(d)}",
          f"  moyenne {x.mean():.1f} µg/m³ ; médiane horaire {x.median():.0f} ; saison sèche (nov.–avr.) {sec.mean():.1f} ; saison des pluies (juin–sept.) {plu.mean():.1f}",
          f"  moyennes mensuelles : " + ", ".join(f"{k}:{v_:.0f}" for k, v_ in mo.items()),
          f"  jours > 15 µg/m³ : {100 * (d > 15).mean():.0f} % ; > 45 : {100 * (d > 45).mean():.0f} %"]
    if cams is not None:
        j = pd.concat([x.rename("o"), cams.rename("c")], axis=1).dropna(); jd = j.resample("D").mean().dropna()
        L.append(f"  CAMS EAC4 : {len(j)} heures communes ; obs {j.o.mean():.0f} contre CAMS {j.c.mean():.0f} µg/m³ → {100 * (j.c.mean() / j.o.mean() - 1):+.0f} % ; "
                 f"r horaire {j.o.corr(j.c):.2f} ; r journalier {jd.o.corr(jd.c):.2f}")
    else: L.append("  CAMS EAC4 : fichiers absents, comparaison non faite")
    L.append("")
sortie = "synthese/statistiques_pm25.txt" if cams is not None else "synthese/statistiques_pm25_sans_cams.txt"   # ne pas écraser la table déposée
txt = "\n".join(L); print(txt); (B / sortie).write_text(txt + "\n")
