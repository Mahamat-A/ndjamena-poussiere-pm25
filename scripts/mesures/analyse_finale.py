"""Analyses sur la série finale (qc = 0) : statistiques, cycle diurne, semaine, CAMS par tranche horaire et type de jour,
excès soir − après-midi ; variante « OpenAQ seul » pour vérifier que les heures récupérées ne changent pas les conclusions."""
import glob, numpy as np, pandas as pd, xarray as xr
SECHE = [11, 12, 1, 2, 3, 4]

def serie(sources=None):
    f = pd.read_csv("ambassade_pm25_finale.csv", index_col=0, parse_dates=True)
    f = f[(f.qc == 0) & ~f.index.duplicated()]
    if sources:
        f = f[f.source.isin(sources)]
    return f["pm25"].asfreq("h")

c = pd.concat(xr.open_dataset(x).sel(latitude=12.1, longitude=15.0, method="nearest").to_dataframe()
              for x in sorted(glob.glob("cams_eac4_ndjamena_20??.nc")))
c.index = pd.DatetimeIndex(c.index).tz_localize("UTC")
cams = c["pm2p5"] * 1e9
m = pd.read_csv("metar_fttj.csv", na_values="M", usecols=["valid", "metar"], parse_dates=["valid"]).set_index("valid")
m.index = m.index.tz_localize("UTC")
pous_j = m["metar"].fillna("").str.contains(r"\s[+-]?(?:VC|BL)?(?:DU|HZ|SA)\s").astype(float).resample("D").mean()
type_j = pd.Series(np.where(pous_j >= 0.25, "poussière", np.where(pous_j == 0, "sans poussière", "intermédiaire")), index=pous_j.index)

def analyse(h, titre):
    print(f"\n######## {titre}")
    j = h.resample("D").agg(["mean", "count"]); dj = j["mean"].where(j["count"] >= 18).dropna()
    mens = dj.groupby(dj.index.month).mean()
    print("jours valides %d | moyenne des jours %.1f | moyenne mensuelle équilibrée %.1f µg/m³" % (len(dj), dj.mean(), mens.mean()))
    print("moyennes mensuelles :", mens.round(0).astype(int).to_dict())
    loc = h.dropna().tz_convert("Africa/Ndjamena"); sec = loc.index.month.isin(SECHE)
    print("cycle diurne médian saison sèche :", loc[sec].groupby(loc[sec].index.hour).median().round(0).astype(int).to_dict())
    djl = loc.resample("D").mean().dropna(); s = djl[djl.index.month.isin(SECHE)]
    print("semaine (saison sèche, lun=0) :", s.groupby(s.index.dayofweek).mean().round(0).astype(int).to_dict())
    o3 = h.rolling("3h", center=True, min_periods=2).mean().reindex(cams.index)
    d = pd.DataFrame({"obs": o3, "cams": cams}).dropna()
    d["hl"] = (d.index.hour + 1) % 24
    d["saison"] = np.where(d.index.month.isin(SECHE), "sèche", "pluies")
    d["type"] = type_j.reindex(d.index.floor("D")).values
    st = lambda g: pd.Series({"n": len(g), "obs": g.obs.mean(), "cams": g.cams.mean(), "biais%": 100 * (g.cams.mean() / g.obs.mean() - 1), "r": g.obs.corr(g.cams)})
    for nom, sel in [("toutes heures", d.hl >= 0), ("après-midi 13–16 h", d.hl.isin([13, 16])), ("soir 19–1 h", d.hl.isin([19, 22, 1]))]:
        print(f"CAMS, {nom} :"); print(d[sel].groupby("saison")[["obs", "cams"]].apply(st).round(2).to_string())
    sd = d[d.saison == "sèche"]
    print("CAMS saison sèche par type de jour (toutes heures, journalier) :")
    dj2 = sd.groupby([sd.index.floor("D"), "type"])[["obs", "cams"]].mean().reset_index(level=1)
    print(dj2.groupby("type")[["obs", "cams"]].apply(st).round(2).to_string())
    jh = sd.groupby([sd.index.floor("D"), "hl"])["obs"].mean().unstack()
    exc = (jh[[19, 22]].mean(axis=1) - jh[[13, 16]].mean(axis=1)).dropna()
    print("excès soir − après-midi (saison sèche) : médiane %.0f µg/m³, positif %.0f %% des %d jours" % (exc.median(), 100 * (exc > 0).mean(), len(exc)))
    return dj

if __name__ == "__main__":
    analyse(serie(), "SÉRIE FINALE (toutes sources, qc = 0)")
    analyse(serie(["openaq"]), "VARIANTE : OpenAQ seul (qc = 0)")
