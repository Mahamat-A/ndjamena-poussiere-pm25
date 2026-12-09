"""Analyse d'une fenêtre WRF-Chem N'Djamena (poussière désertique seule, AFWA, 27/9 km, MYNN, ERA5).

Période analysée : du début à la fin de la fenêtre (les 3 jours de mise en route sont exclus).
Références : PM2.5 de l'ambassade des États-Unis (qc = 0) et METAR de l'aéroport FTTJ. Comparaison : CAMS EAC4 (point 12° N, 15° E).
Contrôle de la colonne : AOD MODIS Deep Blue (images NASA GIBS, Terra ~09:30 et Aqua ~12:30 UTC).

Ce qui est calculé :
  - PM2.5 : poussière désertique WRF face à la mesure (r horaire, moyennes, cycle diurne en heure locale) ;
  - « reste » = mesure − poussière désertique WRF = poussière des routes + combustion + erreur du modèle ;
    part désertique = moyenne WRF / moyenne mesurée sur les heures mesurées ;
  - météo face aux METAR (vent, direction, température) ; visibilité (VIS_DUST d'AFWA) ; heures « DU/HZ/SA » au METAR ;
  - AOD poussière WRF face à CAMS (AOD poussière) et à MODIS (zones N'Djamena ±0,5° et Bodélé–Kanem).

  analyse_fenetre.py DOSSIER_WRF DEBUT FIN NOM [--bilan FICHIER.csv]
  -> DOSSIER_WRF/analyse_<NOM>.csv (horaire), DOSSIER_WRF/fig_analyse_<NOM>.png, une ligne dans le bilan (remplacée si déjà là).
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4, matplotlib, matplotlib.dates
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0, str(Path(__file__).resolve().parent))
import metar_wrf as mw, modis_gibs as mg

RACINE = Path(__file__).resolve().parent.parent
DON = RACINE / "donnees/analyse_mesures"
BILAN = RACINE / "runs/bilan_fenetres.csv"
LOCAL = "Africa/Ndjamena"
BOITES = {"ndjamena": (11.6, 12.6, 14.5, 15.5), "bodele_kanem": (15, 18, 13, 19)}
K, OR, BL, GR, VI = "#222222", "#c0622b", "#1f5fa8", "#9a9a9a", "#6a3d9a"


def cams():
    morceaux = []
    for f in sorted(DON.glob("cams_eac4_ndjamena_20??.nc")):
        with netCDF4.Dataset(f) as d:
            t = pd.DatetimeIndex([pd.Timestamp(str(x), tz="UTC") for x in netCDF4.num2date(d["valid_time"][:], d["valid_time"].units)])
            morceaux.append(pd.DataFrame({"cams_pm25": d["pm2p5"][:, 0, 0] * 1e9, "cams_pm10": d["pm10"][:, 0, 0] * 1e9,
                                          "cams_duaod": d["duaod550"][:, 0, 0], "cams_aod": d["aod550"][:, 0, 0]}, index=t))
    c = pd.concat(morceaux); return c[~c.index.duplicated()]


def modis(run, jours):
    """Moyennes MODIS et WRF (d01) sur les pixels communs, par passage et par zone."""
    with netCDF4.Dataset(run / "aod_poussiere_d01.nc") as d:
        T = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = d["aod_poussiere_550"][:]
        la, lo = d["lat"][:], d["lon"][:]
    lignes, t = [], mg.table()
    for j in jours:
        for sat, h in [("Terra", 9), ("Aqua", 12)]:
            f = mg.telecharger(f"{j:%Y-%m-%d}", sat); ts = pd.Timestamp(f"{j:%Y-%m-%d} {h:02d}:00")
            if f is None or ts not in T:
                continue
            mo, mla, mlo, *_ = mg.lire(f, t)
            g = RegularGridInterpolator((la[:, 0], lo[0, :]), A[T.get_loc(ts)], bounds_error=False)
            LA, LO = np.meshgrid(mla, mlo, indexing="ij"); w = g((LA, LO))
            for z, (a, b, c, e) in BOITES.items():
                q = (LA >= a) & (LA <= b) & (LO >= c) & (LO <= e) & np.isfinite(mo) & np.isfinite(w)
                if q.sum() >= 30:
                    lignes.append({"t": ts.tz_localize("UTC"), "sat": sat, "zone": z, "modis": mo[q].mean(), "wrf": w[q].mean(), "px": int(q.sum())})
    return pd.DataFrame(lignes)


def r(a, b):
    d = pd.concat([a, b], axis=1).dropna()
    return float(d.iloc[:, 0].corr(d.iloc[:, 1])) if len(d) > 5 else np.nan


def analyse(run, debut, fin, nom, bilan=BILAN):
    run = Path(run); P = slice(pd.Timestamp(debut, tz="UTC"), pd.Timestamp(fin, tz="UTC") + pd.Timedelta(hours=23))
    s = pd.read_csv(run / "serie_ndjamena_test_d02.csv", index_col=0, parse_dates=True)
    met = pd.read_csv(run / "metar_wrf_d02.csv", index_col=0, parse_dates=True) if (run / "metar_wrf_d02.csv").exists() else mw.wrf(run)
    aod = pd.read_csv(run / "aod_poussiere_ndjamena_d02.csv", index_col=0, parse_dates=True).iloc[:, 0]
    o = mw.metar(); c = cams()
    h = pd.DataFrame({"obs_pm25": s.obs, "wrf_pm25_pous": s.pm25_poussiere, "wrf_pm10_pous": s.pm10_poussiere,
                      "metar_vent": o.vent10, "wrf_vent": met.vent10, "metar_dir": o.dir10, "wrf_dir": met.dir10,
                      "metar_t2": o.t2, "wrf_t2": met.t2, "metar_vis": o.vis, "wrf_vis_pous": met.vis,
                      "metar_temps_present": o.temps_present, "wrf_aod_pous": aod}).loc[P]
    h = h.join(c.loc[P], how="left")
    h["reste"] = h.obs_pm25 - h.wrf_pm25_pous
    h.to_csv(run / f"analyse_{nom}.csv")
    md = modis(run, pd.date_range(debut, fin, freq="D"))

    m = h.dropna(subset=["obs_pm25"])
    loc = m.index.tz_convert(LOCAL).hour
    pous_metar = h.metar_temps_present.fillna("").str.contains(r"(?:^|\s)[+-]?(?:VC|BL)?(?:DU|HZ|SA)(?:\s|$)")
    o3 = h.obs_pm25.rolling("3h", center=True, min_periods=2).mean()
    e_dir = mw.ecart_dir(h.wrf_dir, h.metar_dir).dropna()
    st = {"fenetre": nom, "debut": debut, "fin": fin, "heures_mesurees": len(m),
          "obs_pm25_moy": m.obs_pm25.mean(), "wrf_pous_pm25_moy": m.wrf_pm25_pous.mean(),
          "part_desertique": m.wrf_pm25_pous.mean() / m.obs_pm25.mean(), "reste_moy": m.reste.mean(),
          "heures_wrf_sup_mesure_%": 100 * (m.reste < 0).mean(),
          "r_horaire": r(m.wrf_pm25_pous, m.obs_pm25), "r_journalier": r(m.wrf_pm25_pous.resample("D").mean(), m.obs_pm25.resample("D").mean()),
          "nuit_obs": m.obs_pm25[(loc >= 0) & (loc < 7)].mean(), "nuit_wrf": m.wrf_pm25_pous[(loc >= 0) & (loc < 7)].mean(),
          "apresmidi_obs": m.obs_pm25[(loc >= 13) & (loc < 18)].mean(), "apresmidi_wrf": m.wrf_pm25_pous[(loc >= 13) & (loc < 18)].mean(),
          "soir_obs": m.obs_pm25[(loc >= 18)].mean(), "soir_wrf": m.wrf_pm25_pous[(loc >= 18)].mean(),
          "metar_heures_DU_HZ_SA_%": 100 * pous_metar[h.metar_vent.notna()].mean(),
          "vent_biais": (h.wrf_vent - h.metar_vent).mean(), "vent_r": r(h.wrf_vent, h.metar_vent),
          "dir_ecart_moy": e_dir.mean(), "dir_ecart_abs": e_dir.abs().mean(), "t2_biais": (h.wrf_t2 - h.metar_t2).mean(),
          "vis_metar_moy_km": h.metar_vis.mean() / 1000, "vis_wrf_moy_km": h.wrf_vis_pous.mean() / 1000,
          "cams_pm25_moy": pd.concat([o3, h.cams_pm25], axis=1).dropna().cams_pm25.mean(),
          "obs_pm25_moy_heures_cams": pd.concat([o3, h.cams_pm25], axis=1).dropna().iloc[:, 0].mean(),
          "r_cams_obs": r(h.cams_pm25, o3), "r_wrf_obs_heures_cams": r(h.wrf_pm25_pous.where(h.cams_pm25.notna()), o3),
          "cams_part_pous_aod": (h.cams_duaod / h.cams_aod).mean(),
          "aod_wrf_moy": h.wrf_aod_pous.where(h.cams_duaod.notna()).mean(), "aod_cams_pous_moy": h.cams_duaod.mean(),
          "r_aod_wrf_cams": r(h.wrf_aod_pous, h.cams_duaod)}
    for z in BOITES:
        q = md[md.zone == z] if len(md) else md
        st[f"modis_{z}_n"] = len(q)
        st[f"modis_{z}_moy"] = q.modis.mean() if len(q) else np.nan
        st[f"wrf_{z}_moy"] = q.wrf.mean() if len(q) else np.nan
        st[f"r_modis_{z}"] = float(q.modis.corr(q.wrf)) if len(q) > 3 else np.nan
    st = {k: (round(float(v), 3) if isinstance(v, (float, np.floating)) else v) for k, v in st.items()}
    b = pd.read_csv(bilan) if Path(bilan).exists() else pd.DataFrame()
    b = pd.concat([b[b.fenetre != nom] if len(b) else b, pd.DataFrame([st])], ignore_index=True)
    Path(bilan).parent.mkdir(parents=True, exist_ok=True); b.to_csv(bilan, index=False)
    figure(h, md, st, run / f"fig_analyse_{nom}.png", nom, pous_metar)
    return st


def figure(h, md, st, sortie, nom, pous_metar):
    plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(3, 2, figsize=(15, 11.5))
    du = h.index[pous_metar]

    def bandes(a):
        for t in du: a.axvspan(t - pd.Timedelta(minutes=30), t + pd.Timedelta(minutes=30), color="#e8c89a", alpha=0.5, lw=0)
    a = ax[0, 0]; bandes(a)
    a.plot(h.index, h.obs_pm25, color=K, lw=1.2, label=f"mesuré, ambassade (moy. {st['obs_pm25_moy']:.0f})")
    a.plot(h.index, h.wrf_pm25_pous, color=OR, lw=1.4, label=f"WRF poussière désertique (moy. {st['wrf_pous_pm25_moy']:.0f}, r {st['r_horaire']:.2f})")
    c3 = h.cams_pm25.dropna(); a.plot(c3.index, c3, ".", color=BL, ms=4, label=f"CAMS PM2.5 total (moy. {st['cams_pm25_moy']:.0f})")
    a.set(ylabel="PM2.5 (µg/m³)", title="a) PM2.5 horaire (beige : poussière ou brume au METAR)"); a.legend(frameon=False, fontsize=8)
    a = ax[0, 1]
    j = h[["obs_pm25", "wrf_pm25_pous"]].dropna().resample("D").mean()
    a.bar(j.index, j.wrf_pm25_pous.clip(upper=j.obs_pm25), 0.8, color=OR, label="poussière désertique (WRF)")
    a.bar(j.index, (j.obs_pm25 - j.wrf_pm25_pous).clip(lower=0), 0.8, bottom=j.wrf_pm25_pous.clip(upper=j.obs_pm25), color=GR,
          label="reste : routes + combustion + erreur")
    exc = j.wrf_pm25_pous > j.obs_pm25
    a.plot(j.index[exc], j.wrf_pm25_pous[exc], "v", color=OR, ms=6, label="WRF au-dessus de la mesure")
    a.plot(j.index, j.obs_pm25, "_", color=K, ms=14, mew=2, label="mesuré")
    a.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%d/%m"))
    a.set(ylabel="PM2.5 journalier (µg/m³)", title=f"b) Partage journalier — part désertique {100 * st['part_desertique']:.0f} %"); a.legend(frameon=False, fontsize=8)
    a = ax[1, 0]
    m = h.dropna(subset=["obs_pm25"]); hl = m.index.tz_convert(LOCAL).hour
    for col, coul, lab in [("obs_pm25", K, "mesuré"), ("wrf_pm25_pous", OR, "WRF poussière désertique"), ("reste", GR, "reste")]:
        g = m.groupby(hl)[col]; a.plot(g.median().index, g.median(), "o-", color=coul, ms=3.5, lw=1.6, label=lab)
    a.axhline(0, color="#bbb", lw=0.6)
    a.set(xticks=range(0, 24, 3), xlabel="heure locale", ylabel="PM2.5 médian (µg/m³)", title="c) Cycle diurne (médianes)"); a.legend(frameon=False, fontsize=8)
    a = ax[1, 1]; bandes(a)
    a.plot(h.index, h.metar_vent, "o", color=K, ms=2.5, label="METAR")
    a.plot(h.index, h.wrf_vent, color=OR, lw=1.3, label=f"WRF (biais {st['vent_biais']:+.1f} m/s, r {st['vent_r']:.2f}, direction {st['dir_ecart_moy']:+.0f}°)")
    a.set(ylabel="vent à 10 m (m/s)", title="d) Vent à l'aéroport"); a.legend(frameon=False, fontsize=8)
    a = ax[2, 0]; bandes(a)
    a.plot(h.index, h.metar_vis / 1000, color=K, lw=1, label=f"METAR, toutes particules (moy. {st['vis_metar_moy_km']:.1f} km)")
    a.plot(h.index, h.wrf_vis_pous / 1000, color=OR, lw=1.3, label=f"WRF, poussière désertique seule (moy. {st['vis_wrf_moy_km']:.1f} km)")
    a.set(ylim=[0, 10.5], ylabel="visibilité (km), plafond 10", title="e) Visibilité à l'aéroport"); a.legend(frameon=False, fontsize=8, loc="lower left")
    a = ax[2, 1]
    a.plot(h.index, h.wrf_aod_pous, color=OR, lw=1.3, label=f"WRF AOD poussière, N'Djamena (moy. {st['aod_wrf_moy']:.2f})")
    cd = h.cams_duaod.dropna(); a.plot(cd.index, cd, ".", color=BL, ms=4, label=f"CAMS AOD poussière (moy. {st['aod_cams_pous_moy']:.2f})")
    if len(md):
        q = md[md.zone == "ndjamena"]
        a.plot(q.t, q.modis, "D", color=VI, ms=5, label=f"MODIS AOD totale, N'Djamena ±0,5° (moy. {st['modis_ndjamena_moy']:.2f})")
        a.plot(q.t, q.wrf, "D", color=OR, mfc="none", ms=5, label="WRF aux mêmes passages")
    a.set(ylabel="AOD 550 nm", title="f) Épaisseur optique"); a.legend(frameon=False, fontsize=8)
    for a in ax.flat:
        if a is not ax[1, 0]:
            a.tick_params(axis="x", labelsize=8)
    fig.suptitle(f"Fenêtre {nom} ({st['debut']} → {st['fin']}) — WRF-Chem AFWA 27/9 km, MYNN, ERA5 ; ambassade, METAR FTTJ, CAMS, MODIS", fontsize=11.5)
    fig.tight_layout(rect=[0, 0, 1, 0.96]); fig.savefig(sortie, dpi=115); plt.close(fig)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    bilan = sys.argv[sys.argv.index("--bilan") + 1] if "--bilan" in sys.argv else BILAN
    if "--bilan" in sys.argv:
        args.remove(bilan)
    st = analyse(*args[:4], bilan=bilan)
    for k, v in st.items():
        print(f"  {k:28s} {v}")
