"""Météo de WRF contre les stations synoptiques (ISD) du domaine, F1, F2, F3, F5 — 09/12/2026.
Pourquoi : tous nos diagnostics renvoient à la météo. On n'avait regardé que le vent à Faya. Ici : vent, direction, calmes, température
et point de rosée à 2 m, sur toutes les stations disponibles, de jour et de nuit, sans nouveau calcul WRF.
WRF : maille la plus proche, d02 (horaire) si la station est dans d02, sinon d01 (toutes les 3 h). Jours de mise en route exclus.
ERA5 aux mêmes stations (met_em, 10 m, toutes les 3 h) pour F2 et F3 : dit si ERA5 lui-même s'accorde avec les stations.
ISD : WND (direction, qualité, type, vitesse ×10, qualité), TMP et DEW (×10 °C) ; qualités retenues 1 et 5 ; vent « calme » = 0.
Nuit = 18–06 UTC (heure locale = UTC+1).
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]; ISD = B / "donnees/isd"
FEN = {"F1 propre": (B / "runs_v2/2020-21_propre/wrf", None, "2021-01-06", "2021-01-19"),
       "F2 poussière": (B / "runs_v2/2020-21_poussiere/wrf", B / "runs_v3/2020-21_poussiere/met_em", "2021-03-18", "2021-03-31"),
       "F3 propre": (B / "runs_v2/2021-22_propre/wrf", B / "runs_v2/2021-22_propre/met_em", "2021-12-19", "2022-01-01"),
       "F5 propre": (B / "tests/2022-23_propre_A300_veg/wrf", None, "2022-12-09", "2022-12-22")}


def fichiers(sid, an):
    f = [ISD / f"domaine/{an}/{sid}.csv"]
    if sid == "64700099999": f = [ISD / f"ndjamena_complet/{an}.csv"]
    if sid == "64753099999": f = [ISD / f"faya_complet/{an}.csv"]
    return [x for x in f if x.exists() and x.stat().st_size > 2000]


def lire_station(sid):
    T = []
    for an in (2021, 2022):
        for f in fichiers(sid, an):
            d = pd.read_csv(f, low_memory=False, usecols=lambda c: c in ("STATION", "NAME", "LATITUDE", "LONGITUDE", "DATE", "WND", "TMP", "DEW"))
            T.append(d)
    if not T: return None
    d = pd.concat(T); d["t"] = pd.to_datetime(d.DATE)
    w = d.WND.astype(str).str.split(","); d["dir"] = pd.to_numeric(w.str[0], errors="coerce"); d["v"] = pd.to_numeric(w.str[3], errors="coerce") / 10
    okv = w.str[4].isin(["1", "5"]) & (d.v < 90); okd = w.str[1].isin(["1", "5"]) & (d.dir <= 360)
    d.loc[~okv, "v"] = np.nan; d.loc[~okd | (d.v == 0), "dir"] = np.nan
    for c in ("TMP", "DEW"):
        x = d[c].astype(str).str.split(","); val = pd.to_numeric(x.str[0], errors="coerce") / 10
        d[c.lower()] = np.where(x.str[1].isin(["1", "5"]) & (val.abs() < 90), val, np.nan)
    d = d[d.t.dt.minute == 0]
    meta = (d.NAME.iloc[0].split(",")[0].title(), float(d.LATITUDE.iloc[0]), float(d.LONGITUDE.iloc[0]))
    return meta, d.groupby("t")[["v", "dir", "tmp", "dew"]].mean()


def td(q, p):
    e = q * p / (0.622 + q) / 100.0; e = np.maximum(e, 1e-3)
    return 243.5 * np.log(e / 6.112) / (17.67 - np.log(e / 6.112))


def serie_wrf(run, la0, lo0):
    """Série horaire/3-h WRF à la maille la plus proche ; d02 si dedans, sinon d01."""
    for dom in ("d02", "d01"):
        fs = sorted(glob.glob(str(run / f"wrfout_{dom}_*")))
        with netCDF4.Dataset(fs[0]) as d:
            la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0])
        if dom == "d02" and not (la.min() + 0.2 < la0 < la.max() - 0.2 and lo.min() + 0.2 < lo0 < lo.max() - 0.2): continue
        j, i = np.unravel_index(((la - la0) ** 2 + ((lo - lo0) * np.cos(np.radians(la0))) ** 2).argmin(), la.shape)
        rows = []
        for f in fs:
            try: d = netCDF4.Dataset(f)
            except OSError: continue
            with d:
                ca, sa = (np.asarray(d["COSALPHA"][0, j, i]), np.asarray(d["SINALPHA"][0, j, i])) if "COSALPHA" in d.variables else (1.0, 0.0)
                for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                    u, v = float(d["U10"][k, j, i]), float(d["V10"][k, j, i]); ue, ve = u * ca - v * sa, u * sa + v * ca
                    rows.append({"t": pd.Timestamp(t.replace("_", " ")), "v": np.hypot(ue, ve), "dir": (np.degrees(np.arctan2(-ue, -ve)) + 360) % 360,
                                 "tmp": float(d["T2"][k, j, i]) - 273.15, "dew": float(td(d["Q2"][k, j, i], d["PSFC"][k, j, i]))})
        return dom, pd.DataFrame(rows).drop_duplicates("t").set_index("t")


def serie_era5(met, la0, lo0):
    fs = sorted(glob.glob(str(met / "met_em.d01.*")))
    with netCDF4.Dataset(fs[0]) as d:
        la, lo = np.asarray(d["XLAT_M"][0]), np.asarray(d["XLONG_M"][0])
        ca, sa = np.asarray(d["COSALPHA"][0]), np.asarray(d["SINALPHA"][0])
    j, i = np.unravel_index(((la - la0) ** 2 + ((lo - lo0) * np.cos(np.radians(la0))) ** 2).argmin(), la.shape)
    rows = []
    for f in fs:
        with netCDF4.Dataset(f) as d:
            u = 0.5 * (d["UU"][0, 0, j, i] + d["UU"][0, 0, j, i + 1]); v = 0.5 * (d["VV"][0, 0, j, i] + d["VV"][0, 0, j + 1, i])
            ue, ve = u * ca[j, i] - v * sa[j, i], u * sa[j, i] + v * ca[j, i]
            rows.append({"t": pd.Timestamp(Path(f).name[11:30].replace("_", " ")), "v": float(np.hypot(ue, ve))})
    return pd.DataFrame(rows).set_index("t")


def ecart_dir(a, b):
    return (a - b + 180) % 360 - 180


IDS = sorted({Path(f).stem for f in glob.glob(str(ISD / "domaine/*/*.csv"))} | {"64700099999", "64753099999"})
ST = {s: r for s in IDS if (r := lire_station(s)) is not None}
lignes, tab = [], []
for fen, (run, met, deb, fin) in FEN.items():
    deb, fin = pd.Timestamp(deb), pd.Timestamp(fin) + pd.Timedelta(days=1)
    for sid, ((nom, la0, lo0), o) in ST.items():
        o = o[(o.index >= deb) & (o.index < fin)]
        if o.v.notna().sum() < 40: continue
        dom, w = serie_wrf(run, la0, lo0)
        m = o.join(w, rsuffix="_w", how="inner")
        if m.v.notna().sum() < 40: continue
        nuit = (m.index.hour >= 18) | (m.index.hour < 6)
        r = {"fenêtre": fen, "station": nom, "lat": la0, "lon": lo0, "dom": dom, "n": int(m.v.notna().sum()),
             "v_obs": m.v.mean(), "v_wrf": m.v_w.mean(), "biais_v": (m.v_w - m.v).mean(), "biais_v_nuit": (m.v_w - m.v)[nuit].mean(),
             "biais_v_jour": (m.v_w - m.v)[~nuit].mean(), "r_v": m.v.corr(m.v_w),
             "calme_obs": 100 * (m.v[m.v.notna()] < 1).mean(), "calme_wrf": 100 * (m.v_w[m.v.notna()] < 1).mean(),
             "biais_dir": np.nanmedian(ecart_dir(m.dir_w, m.dir)[m.v >= 3]),
             "biais_t": (m.tmp_w - m.tmp).mean(), "biais_t_nuit": (m.tmp_w - m.tmp)[nuit].mean(), "biais_t_jour": (m.tmp_w - m.tmp)[~nuit].mean(),
             "biais_td": (m.dew_w - m.dew).mean()}
        if met is not None:
            e = o.join(serie_era5(met, la0, lo0), rsuffix="_e", how="inner").dropna(subset=["v", "v_e"])
            r["biais_v_era5"] = (e.v_e - e.v).mean() if len(e) > 20 else np.nan
        tab.append(r)
T = pd.DataFrame(tab); T.to_csv(B / "synthese/eval_meteo_stations.csv", index=False)
pd.set_option("display.width", 250)
cols = ["fenêtre", "station", "lat", "dom", "n", "v_obs", "v_wrf", "biais_v", "biais_v_nuit", "biais_v_jour", "biais_v_era5", "r_v",
        "calme_obs", "calme_wrf", "biais_dir", "biais_t", "biais_t_nuit", "biais_t_jour", "biais_td"]
txt = ("Météo WRF contre stations ISD (vent 10 m en m/s ; calmes = % d'heures < 1 m/s ; direction : écart médian WRF − station pour vent ≥ 3 m/s ;"
       " T et Td à 2 m en °C ; biais_v_era5 = ERA5 − station)\n" + T[cols].sort_values(["fenêtre", "lat"], ascending=[True, False]).round(1).to_string(index=False))
g = T.groupby("fenêtre")[["biais_v", "biais_v_nuit", "biais_v_jour", "biais_v_era5", "r_v", "calme_obs", "calme_wrf", "biais_t_nuit", "biais_t_jour", "biais_td"]].median()
txt += "\n\nMédianes sur les stations :\n" + g.round(2).to_string()
print(txt); (B / "synthese/eval_meteo_stations.txt").write_text(txt + "\n")

fig, ax = plt.subplots(1, 3, figsize=(16, 5))
cf = {"F1 propre": "#7a9cc6", "F2 poussière": "#b3352a", "F3 propre": "#2c5d8f", "F5 propre": "#9a9a9a"}
for fen, g_ in T.groupby("fenêtre"):
    ax[0].scatter(g_.v_obs, g_.v_wrf, s=28, color=cf[fen], label=fen.replace(" propre", ", little dust").replace(" poussière", ", dust storms"))
    ax[1].scatter(g_.lat, g_.biais_v_nuit, s=28, color=cf[fen], marker="v"); ax[1].scatter(g_.lat, g_.biais_v_jour, s=28, color=cf[fen], marker="^")
    ax[2].scatter(g_.lat, g_.biais_t_nuit, s=28, color=cf[fen], marker="v"); ax[2].scatter(g_.lat, g_.biais_t_jour, s=28, color=cf[fen], marker="^")
mx = max(T.v_obs.max(), T.v_wrf.max()) + 0.5; ax[0].plot([0, mx], [0, mx], color="0.5", lw=0.8)
ax[0].set(xlabel="mean station wind (m/s)", ylabel="mean WRF wind (m/s)", title="10 m wind: each point = one station, one window")
ax[0].legend(frameon=False, fontsize=8)
for a, t in ((ax[1], "wind bias WRF − station (m/s)"), (ax[2], "2 m temperature bias WRF − station (°C)")):
    a.axhline(0, color="0.5", lw=0.8); a.set(xlabel="station latitude (°N)", ylabel=t)
    a.axvline(12.13, color="0.7", ls=":", lw=1); a.text(12.2, a.get_ylim()[1], "N'Djamena", fontsize=8, color="0.4", va="top")
ax[1].set_title("▼ night (18–06 UTC)   ▲ day"); ax[2].set_title("▼ night (18–06 UTC)   ▲ day")
for a in ax: a.spines[["top", "right"]].set_visible(False)
out = B / "synthese/fig_eval_meteo_stations.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
