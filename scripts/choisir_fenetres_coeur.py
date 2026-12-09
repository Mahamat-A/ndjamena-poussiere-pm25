"""Choix des 10 fenêtres WRF-Chem : par saison sèche (nov–mars), 14 jours les plus poussiéreux
et 14 jours les plus propres (METAR FTTJ), avec ≥ 11 jours de mesure valides (≥ 18 h, qc = 0)."""
import numpy as np, pandas as pd
L, SPIN = 14, 3
m = pd.read_csv("metar_fttj.csv", na_values="M", usecols=["valid", "metar"], parse_dates=["valid"]).set_index("valid")
pous = m["metar"].fillna("").str.contains(r"\s[+-]?(?:VC|BL)?(?:DU|HZ|SA)\s").astype(float).resample("D").mean()
a = pd.read_csv("ambassade_pm25_finale.csv", index_col=0, parse_dates=True)
a = a[a.qc == 0].pm25; a.index = a.index.tz_convert(None)
j = a.resample("D").agg(["mean", "count"]); valide = (j["count"] >= 18).reindex(pous.index, fill_value=False)
pm = j["mean"].where(j["count"] >= 18).reindex(pous.index)
lignes = []
for an in range(2020, 2025):
    deb, fin = pd.Timestamp(f"{an}-11-01") + pd.Timedelta(days=SPIN), pd.Timestamp(f"{an+1}-03-31")
    cands = []
    for d0 in pd.date_range(deb, fin - pd.Timedelta(days=L - 1)):
        jj = pd.date_range(d0, periods=L)
        if valide.reindex(jj).sum() >= 11:
            cands.append((d0, pous.reindex(jj).mean(), valide.reindex(jj).sum(), pm.reindex(jj).mean()))
    c = pd.DataFrame(cands, columns=["debut", "pous", "nval", "pm"])
    sale = c.loc[c.pous.idxmax()]
    loin = (c.debut - sale.debut).abs() >= pd.Timedelta(days=L + SPIN)
    c2 = c[loin & c.debut.dt.month.isin([12,1,2]) & (c.debut + pd.Timedelta(days=L-1)).dt.month.isin([12,1,2])]; propre = c2.loc[c2.pous.idxmin()]
    for typ, w in [("poussière", sale), ("propre", propre)]:
        lignes.append({"saison": f"{an}-{str(an+1)[2:]}", "type": typ, "mise_en_route": (w.debut - pd.Timedelta(days=SPIN)).date(),
                       "debut": w.debut.date(), "fin": (w.debut + pd.Timedelta(days=L - 1)).date(),
                       "heures_pous_%": round(100 * w.pous), "jours_mesures": int(w.nval), "pm25_moy": round(w.pm)})
t = pd.DataFrame(lignes); print(t.to_string(index=False)); t.to_csv("fenetres_wrf_cœur.csv", index=False)
