"""Fusionne OpenAQ (n° 8553) et l'archive horaire AirNow (148CHD010001).
Convention vérifiée le 15/01/2021 : valeur du fichier AirNow HourlyData_H (début d'heure, UTC) = valeur OpenAQ horodatée H+1 h UTC (fin d'heure).
OpenAQ est prioritaire ; -999 et valeurs négatives retirées. Sortie : ambassade_pm25_fusion.csv (horodatage fin d'heure, UTC)."""
import pandas as pd
o = pd.read_csv("ambassade_pm25_propre.csv", index_col=0, parse_dates=True)["pm25"].dropna()
lignes = [l.rstrip("\n").split("|") for l in open("airnow_recup.txt") if "ABSENT" not in l]
# date et heure lues dans la ligne AirNow elle-même (quelques lignes ont perdu le chemin du fichier en écriture parallèle)
a = pd.Series([float(l[-2]) for l in lignes],
              index=pd.to_datetime([l[-9] + " " + l[-8] for l in lignes], format="%m/%d/%y %H:%M", utc=True) + pd.Timedelta(hours=1))
a = a[~a.index.duplicated()]
a = a[a >= 0]
nouv = a[~a.index.isin(o.index)]
f = pd.concat([o.rename("pm25").to_frame().assign(source="openaq"), nouv.rename("pm25").to_frame().assign(source="airnow")]).sort_index()
f.to_csv("ambassade_pm25_fusion.csv")
h = f["pm25"].resample("h").mean()
avant = o.resample("h").mean()
print("heures ajoutées par AirNow :", len(nouv))
print("complétude horaire avant / après :", round(100 * avant.notna().mean(), 1), "/", round(100 * h.reindex(avant.index).notna().mean(), 1), "%")
for nom, s in [("avant", avant), ("après", h)]:
    j = s.resample("D").count()
    print(nom, "jours ≥ 18 h :", int((j >= 18).sum()), "| par année :", (j >= 18).groupby(j.index.year).sum().to_dict())
