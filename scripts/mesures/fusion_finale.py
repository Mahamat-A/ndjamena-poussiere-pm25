"""Merged hourly PM2.5 series of the US Embassy in N'Djamena: AirNow and OpenAQ, both in UTC, time = END of the hour. Rewritten on 22/12/2026 (clock).
Column source: airnow | openaq. Quality column qc (0 = good; bits add up): 1 = 985 or more (ceiling of the BAM-1020, also its error value),
2 = same value for at least 4 hours, 4 = isolated jump > 300 above both neighbours, 8 = Invalid or Suspect in the official 2021 file.
CLOCK. Chad is UTC+1 all year. AirNow files are in GMT, start of the hour (AirNow, Hourly Data File fact sheet): we add 1 h and nothing else.
The official 2021 file ("LT") follows EUROPEAN summer time: 03:00 appears twice on 31/10/2021, and it equals AirNow at T until 27/03, T+1 until 30/10, then T.
OpenAQ inherited this clock until June 2022 (1 h late in summer); it is 1 h EARLY from 05/11/2023 to 20/03/2024, and correct otherwise.
From 09/08 to 04/11/2023 the two copies disagree: OpenAQ is kept as it is, and the clock is uncertain by 1 h.
The merges published in versions 1.0.0 to 1.0.2 were wrong by 1 h for about half of the hours (US summer time had been applied to AirNow).
Independent check: verifier_horloge.py (airport visibility and sunset). AirNow comes first where both exist.
Input: donnees/brut/ (raw AirNow lines, OpenAQ site 8553, official 2021 file). Output: donnees/ambassade_pm25_finale.csv."""
from pathlib import Path
import pandas as pd, numpy as np
D = Path(__file__).resolve().parents[2] / "donnees"; B = D / "brut"
H = pd.Timedelta(hours=1)

def lire_airnow(fichier):
    lignes = [l.rstrip("\n").split("|") for l in open(B / fichier) if "ABSENT" not in l and l.count("|") >= 8]
    s = pd.Series([float(l[-2]) for l in lignes], index=pd.to_datetime([l[-9] + " " + l[-8] for l in lignes], format="%m/%d/%y %H:%M", utc=True) + H)
    return s[~s.index.duplicated() & (s >= 0)]

def ete_europe(t_utc):   # True during European summer time
    return np.array([bool(x.dst()) for x in pd.DatetimeIndex(t_utc).tz_convert("Europe/Paris")])

o = pd.read_csv(B / "openaq_8553.csv", index_col=0, parse_dates=True)["pm25"].dropna(); o = o[~o.index.duplicated()]
dec = np.zeros(len(o), int)
dec[(o.index < pd.Timestamp("2022-07-01", tz="UTC")) & ete_europe(o.index - 2 * H)] = -1   # minus 2 h: the raw time is itself 1 h late; at the October change the repeated hour (03:00 local) exists once in OpenAQ, with its first value
dec[(o.index >= pd.Timestamp("2023-11-05 05:00", tz="UTC")) & (o.index < pd.Timestamp("2024-03-21", tz="UTC"))] = 1
o.index = o.index + pd.to_timedelta(dec, unit="h"); o = o[~o.index.duplicated()].sort_index()
n = pd.concat([lire_airnow(x) for x in ("airnow_recup.txt", "airnow_recup3.txt", "airnow_recup4.txt")]); n = n[~n.index.duplicated()].sort_index()
com = o.index.intersection(n.index); egal = abs(o[com] - n[com]) < 0.51
f = pd.concat([n.to_frame("pm25").assign(source="airnow"), o[~o.index.isin(n.index)].to_frame("pm25").assign(source="openaq")]).sort_index()
h = f["pm25"].asfreq("h")
qc = pd.Series(0, index=h.index)
qc[h >= 985] |= 1
bloc = (h != h.shift()).cumsum(); long = h.groupby(bloc).transform("size")
qc[(long >= 4) & h.notna()] |= 2
voisins = pd.concat([h.shift(1), h.shift(-1)], axis=1)
qc[((h - voisins.max(axis=1)) > 300) & voisins.notna().all(axis=1)] |= 4
# 8 = marquée Invalid ou Suspect dans le fichier officiel 2021 (Zenodo 10.5281/zenodo.16455539, Yarber & Jenkins)
y = pd.read_csv(B / "NDjamena_PM2.5_2021_YTD.csv")
y["t"] = pd.to_datetime(y["Date (LT)"], format="%Y-%m-%d %I:%M %p").dt.tz_localize("Etc/GMT-1").dt.tz_convert("UTC")
y["t"] = y["t"] - pd.to_timedelta(ete_europe(y["t"] - 2 * H).astype(int), unit="h")   # European summer time in the official file
mauvais = y[y["QC Name"].isin(["Invalid", "Suspect"])]["t"]
qc[qc.index.isin(mauvais)] |= 8
f["qc"] = qc.reindex(f.index).astype(int)
f.to_csv(D / "ambassade_pm25_finale.csv")

if __name__ == "__main__":
    tot = len(pd.date_range("2020-08-02 21:00", "2025-03-25 00:00", freq="h"))
    incertain = (com >= pd.Timestamp("2023-08-09", tz="UTC")) & (com < pd.Timestamp("2023-11-05 05:00", tz="UTC"))
    print(f"heures communes à AirNow et OpenAQ : {len(com)} ; égales {100 * egal[~incertain].mean():.1f} % (hors 09/08-04/11/2023 : {int((~incertain).sum())} h) ; {100 * egal[incertain].mean():.0f} % dans cette période ({int(incertain.sum())} h)")
    print("heures par source :", f.source.value_counts().to_dict(), "| total", len(f), "(%.1f %% de la période)" % (100 * len(f) / tot))
    print("taux de contrôle non nul par source (%) :", f.groupby("source")["qc"].apply(lambda q: round(100 * (q > 0).mean(), 2)).to_dict())
    for b, nom in [(1, "saturation ≥985"), (2, "bloquée ≥4 h"), (4, "pic isolé"), (8, "invalide officiel 2021")]:
        print(f"  {nom} :", f[(f.qc & b) > 0].groupby("source").size().to_dict())
    print("médiane par source :", f.groupby("source")["pm25"].median().round(0).to_dict())
    hh = f["pm25"].resample("h").mean(); j = hh.resample("D").count()
    print("jours ≥ 18 h :", int((j >= 18).sum()), "| par année :", (j >= 18).groupby(j.index.year).sum().to_dict())
    print("complétude horaire par année (%) :", hh.notna().groupby(hh.index.year).mean().mul(100).round(0).to_dict())
