"""Compare CAMS EAC4 (point N'Djamena) aux mesures de l'ambassade et aux codes poussière METAR de FTTJ."""
import glob, xarray as xr, pandas as pd, numpy as np
c = pd.concat(xr.open_dataset(f).sel(latitude=12.1, longitude=15.0, method="nearest").to_dataframe()
              for f in sorted(glob.glob("cams_eac4_ndjamena_20??.nc")))
c.index = pd.DatetimeIndex(c.index).tz_localize("UTC")
c = c[["pm2p5", "pm10", "duaod550", "aod550"]].copy(); c[["pm2p5", "pm10"]] *= 1e9
c["frac_pous"] = c["duaod550"] / c["aod550"]
o = pd.read_csv("ambassade_pm25_propre.csv", index_col=0, parse_dates=True)["pm25"]
o3 = o.rolling("3h", center=True, min_periods=2).mean().reindex(c.index)
m = pd.read_csv("metar_fttj.csv", na_values="M", usecols=["valid", "metar", "vsby"], parse_dates=["valid"]).set_index("valid")
m.index = m.index.tz_localize("UTC")
dust_h = m["metar"].fillna("").str.contains(r"\s[+-]?(?:VC|BL)?(?:DU|HZ|SA)\s").astype(float)
J = pd.DataFrame({"obs": o.resample("D").mean().where(o.resample("D").count() >= 18),
                  "cams": c["pm2p5"].resample("D").mean(), "frac_pous": c["frac_pous"].resample("D").mean(),
                  "dust_metar": dust_h.resample("D").mean(), "vis_min_km": (m["vsby"] * 1.609).resample("D").min()}).dropna(subset=["obs", "cams"])
J["saison"] = np.where(J.index.month.isin([11, 12, 1, 2, 3, 4]), "sèche", "pluies")
J["type"] = np.where(J["dust_metar"] >= 0.25, "poussière", np.where(J["dust_metar"] == 0, "sans poussière", "intermédiaire"))
def st(g):
    return pd.Series({"n": len(g), "obs": g.obs.mean(), "cams": g.cams.mean(), "biais_%": 100 * (g.cams.mean() / g.obs.mean() - 1),
                      "r": g[["obs", "cams"]].corr().iloc[0, 1], "r_log": np.log(g[["obs", "cams"]]).corr().iloc[0, 1]})
if __name__ == "__main__":
    print("TOUT :", st(J).round(2).to_dict())
    print(J.groupby("saison")[["obs", "cams"]].apply(st).round(2))
    print(J[J.saison == "sèche"].groupby("type")[["obs", "cams"]].apply(st).round(2))
    s = J[J.saison == "sèche"]
    print("saison sèche : corr obs/jours poussière METAR %.2f ; corr obs/visibilité min %.2f ; fraction poussière CAMS moyenne %.2f"
          % (s[["obs", "dust_metar"]].corr().iloc[0, 1], s[["obs", "vis_min_km"]].corr().iloc[0, 1], s.frac_pous.mean()))
    seche = c.index.month.isin([11, 12, 1, 2, 3, 4]) & o3.notna().values
    print("cycle diurne saison sèche, heure UTC (locale = UTC+1), médianes obs / cams :")
    print(pd.DataFrame({"obs": o3[seche].groupby(o3[seche].index.hour).median(),
                        "cams": c["pm2p5"][seche].groupby(c[seche].index.hour).median()}).round(0).T)
    J.to_csv("comparaison_journaliere.csv")
