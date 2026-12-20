"""[19/12/2026 : OpenAQ recalé d'1 h sur 4 intervalles, voir RECALE.] Série finale N'Djamena : OpenAQ (prioritaire) + AirNow passe 2 (jours absents d'OpenAQ) + AirNow passe 3 (anciens -999 / heures isolées).
Colonne source : openaq | airnow_absent | airnow_ex999. Contrôles qualité (colonne qc, 0 = bon ; 8 = invalide/suspect officiel 2021) :
  1 = valeur ≥ 985 (saturation probable du BAM-1020), 2 = valeur identique ≥ 4 h de suite (appareil bloqué),
  4 = saut > 300 µg/m³ par rapport aux deux heures voisines (pic isolé). Horodatage : fin d'heure, UTC."""
import pandas as pd, numpy as np

def lire_airnow(fichier):
    lignes = [l.rstrip("\n").split("|") for l in open(fichier) if "ABSENT" not in l and l.count("|") >= 8]
    s = pd.Series([float(l[-2]) for l in lignes],
                  index=pd.to_datetime([l[-9] + " " + l[-8] for l in lignes], format="%m/%d/%y %H:%M", utc=True) + pd.Timedelta(hours=1))
    # pendant l'heure d'été américaine, l'heure AirNow est en avance d'1 h (vérifié sur le fichier officiel 2021 de Yarber & Jenkins)
    ete_us = s.index.tz_convert("America/New_York").map(lambda t: t.dst().total_seconds() > 0)
    s.index = s.index + pd.to_timedelta(ete_us.astype(int), unit="h")
    s = s[~s.index.duplicated()]
    return s[s >= 0]

o = pd.read_csv("ambassade_pm25_propre.csv", index_col=0, parse_dates=True)["pm25"].dropna()
# Recalage d'OpenAQ (audit du 19/12/2026) : sur ces intervalles, OpenAQ est en AVANCE d'1 h (sa valeur datée T est celle de l'heure T+1).
# Preuves : AirNow corrigé = fichier officiel 2021 à 100 % ; OpenAQ(T) = AirNow(T+1) à 90–100 % (2022-10, 2023-03/04, 2023-11 → 2024-10) ;
# bascules aux changements d'heure américains ; corrélation ΔPM / chute de visibilité METAR décalée d'1 h dans ces périodes seulement.
# Mai–août 2023 : pas de recouvrement, laissé tel quel (hors saison sèche). Details: ERRATA.md, Section 5.
RECALE = [("2022-09-01 00:00", "2022-11-06 06:00"), ("2023-03-12 07:00", "2023-04-30 23:00"),
          ("2023-11-05 06:00", "2024-11-03 06:00"), ("2025-03-09 07:00", "2025-12-31 23:00")]
dec = pd.Series(False, index=o.index)
for a_, b_ in RECALE: dec |= (o.index >= pd.Timestamp(a_, tz="UTC")) & (o.index < pd.Timestamp(b_, tz="UTC"))
o.index = o.index + pd.to_timedelta(dec.astype(int).values, unit="h")
o = o[~o.index.duplicated(keep="last")].sort_index()
a2 = lire_airnow("airnow_recup.txt")
a3 = pd.concat([lire_airnow("airnow_recup3.txt"), lire_airnow("airnow_recup4.txt")])
a3 = a3[~a3.index.duplicated()]
a2 = a2[~a2.index.isin(o.index)]
a3 = a3[~a3.index.isin(o.index) & ~a3.index.isin(a2.index)]
f = pd.concat([o.to_frame("pm25").assign(source="openaq"), a2.to_frame("pm25").assign(source="airnow_absent"),
               a3.to_frame("pm25").assign(source="airnow_ex999")]).sort_index()
h = f["pm25"].asfreq("h")
qc = pd.Series(0, index=h.index)
qc[h >= 985] |= 1
bloc = (h != h.shift()).cumsum(); long = h.groupby(bloc).transform("size")
qc[(long >= 4) & h.notna()] |= 2
voisins = pd.concat([h.shift(1), h.shift(-1)], axis=1)
qc[((h - voisins.max(axis=1)) > 300) & voisins.notna().all(axis=1)] |= 4
# 8 = marquée Invalid ou Suspect dans le fichier officiel 2021 (Zenodo 10.5281/zenodo.16455539, Yarber & Jenkins)
y = pd.read_csv("../yarber/zenodo/NDjamena_PM2.5_2021_YTD.csv")
y["t"] = pd.to_datetime(y["Date (LT)"], format="%Y-%m-%d %I:%M %p").dt.tz_localize("Etc/GMT-1").dt.tz_convert("UTC")
mauvais = y[y["QC Name"].isin(["Invalid", "Suspect"])]["t"]
qc[qc.index.isin(mauvais)] |= 8
f["qc"] = qc.reindex(f.index).astype(int)
f.to_csv("ambassade_pm25_finale.csv")

if __name__ == "__main__":
    tot = len(pd.date_range("2020-08-02 21:00", "2025-03-25 00:00", freq="h"))
    print("heures par source :", f.source.value_counts().to_dict(), "| total", len(f), "(%.1f %% de la période)" % (100 * len(f) / tot))
    print("taux de contrôle non nul par source (%) :", f.groupby("source")["qc"].apply(lambda q: round(100 * (q > 0).mean(), 2)).to_dict())
    for b, nom in [(1, "saturation ≥985"), (2, "bloquée ≥4 h"), (4, "pic isolé"), (8, "invalide officiel 2021")]:
        print(f"  {nom} :", f[(f.qc & b) > 0].groupby("source").size().to_dict())
    print("médiane par source :", f.groupby("source")["pm25"].median().round(0).to_dict())
    hh = f["pm25"].resample("h").mean(); j = hh.resample("D").count()
    print("jours ≥ 18 h :", int((j >= 18).sum()), "| par année :", (j >= 18).groupby(j.index.year).sum().to_dict())
    print("complétude horaire par année (%) :", hh.notna().groupby(hh.index.year).mean().mul(100).round(0).to_dict())
