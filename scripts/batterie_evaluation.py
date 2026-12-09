"""Batterie d'évaluation FIXE d'une simulation WRF-Chem (fenêtre ou test), décidée le 04/12/2026.

Règle : les critères sont écrits AVANT de voir les résultats et ne se changent pas après coup.
Si un critère échoue, on cherche d'abord une erreur de CONFIGURATION, pas une explication physique.
Le partage poussière / reste (critère 8) n'est calculé que si les critères 1 à 7 passent.

  batterie_evaluation.py DOSSIER_RUN NOM DEBUT FIN
  (DOSSIER_RUN contient wrfout_d01/d02, namelist.input, analyse.out et aod_poussiere_d01.nc, produits par analyse_fenetre.py
   et aod_poussiere.py)
Sorties : DOSSIER_RUN/batterie.md (fiche) et DOSSIER_RUN/batterie.json
"""
import glob, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
from scipy.interpolate import RegularGridInterpolator

sys.path.insert(0, str(Path(__file__).resolve().parent))
import modis_gibs as mg

# ---------------- critères : version 1 FIGÉE le 04/12/2026 (validée par l'auteur) — ne plus modifier ----------------
# Toute nouvelle version doit être datée, justifiée AVANT de voir les résultats concernés, et l'ancienne gardée.
CRITERES = {
    "1_processus": "dépôt sec (DRYDEPVEL) > 0 sur terre, émission > 0, et si aer_ra_feedback=1 : épaisseur optique interne > 0",
    "2_sources": "contraste d'épaisseur optique Bodélé / Kanem de WRF à moins d'un facteur 2 de celui de MODIS (mêmes passages et pixels)",
    "3_gradient": "baisse Bodélé → N'Djamena de WRF ≥ la moitié de celle de MODIS (épaisseur optique, mêmes passages)",
    "4_colonne_ville": "WRF poussière / MODIS total au-dessus de N'Djamena entre 0,5 et 2",
    "5_sol": "PM2.5 poussière WRF moyen ≤ PM2.5 mesuré total moyen (ambassade)",
    "6_temps": "corrélation journalière ≥ 0,6 et rapport WRF/mesure de l'après-midi ≤ 1,5 × rapport moyen",
    "7_meteo": "biais de vent à 10 m < 1 m/s en valeur absolue (température : biais < 2 °C en valeur absolue, indicatif)",
}
ZONES = {"bodele": (16.0, 17.8, 16.5, 19.0), "kanem": (13.0, 16.0, 14.0, 18.0)}
BOD, NDJ = (17.0, 18.0), (12.13, 15.05)

run, nom, debut, fin = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
nl = (run / "namelist.input").read_text()
opt = lambda k: int(re.search(rf"\b{k}\s*=\s*(\d+)", nl).group(1)) if re.search(rf"\b{k}\s*=\s*(\d+)", nl) else None
st = {}
for l in (run / "analyse.out").read_text().splitlines():
    p = l.split()
    if len(p) == 2:
        try: st[p[0]] = float(p[1])
        except ValueError: st[p[0]] = p[1]
res, val = {}, {}

# 1. processus : sur le 1er fichier d01 après la mise en route et le dernier
f01 = [p for p in sorted(glob.glob(str(run / "wrfout_d01_*"))) if debut <= Path(p).name[11:21] <= fin]
with netCDF4.Dataset(f01[len(f01) // 2]) as d:
    terre = d["LANDMASK"][0] > 0.5
    dv = np.asarray(d["DRYDEPVEL"][:])[:, terre]
    val["depot_median_cm_s"] = float(np.median(dv) * 100)
    tau = [v for v in ("TAUAER2", "EXTCOF55") if v in d.variables]
    val["optique_interne_max"] = float(np.asarray(d[tau[0]][:]).max()) if tau else None
with netCDF4.Dataset(f01[0]) as a, netCDF4.Dataset(f01[-1]) as b:
    E = (np.asarray(b["TOT_EDUST"][-1]) - np.asarray(a["TOT_EDUST"][0])) * 1e3          # g/m² sur la période analysée
    la, lo = np.asarray(a["XLAT"][0]), np.asarray(a["XLONG"][0])
val["emission_totale_g_m2_max"] = float(E.max())
fb = opt("aer_ra_feedback") or 0
ok1 = val["depot_median_cm_s"] > 0 and val["emission_totale_g_m2_max"] > 0 and (fb == 0 or (val["optique_interne_max"] or 0) > 0)
val["aer_ra_feedback"], val["chem_opt"], val["gas_drydep_opt"], val["dust_veg"] = fb, opt("chem_opt"), opt("gas_drydep_opt"), opt("dust_veg") or 0
res["1_processus"] = ok1

# 2. sources : émissions par m² (information) ; le critère lui-même est calculé avec MODIS plus bas
em = {z: float(E[(la >= p) & (la <= q) & (lo >= r) & (lo <= s)].mean()) for z, (p, q, r, s) in ZONES.items()}
val["emission_bodele_g_m2"], val["emission_kanem_g_m2"] = em["bodele"], em["kanem"]
val["rapport_emission_bodele_kanem"] = em["bodele"] / em["kanem"] if em["kanem"] > 0 else np.inf

# 3. gradient Bodélé → N'Djamena (cartes moyennes aux mêmes passages et pixels)
with netCDF4.Dataset(run / "aod_poussiere_d01.nc") as d:
    T = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = d["aod_poussiere_550"][:]
    alat, alon = d["lat"][:], d["lon"][:]
tab, accm, accw, n = mg.table(), None, None, None
for j in pd.date_range(debut, fin, freq="D"):
    for sat, h in [("Terra", 9), ("Aqua", 12)]:
        p = mg.DOS / f"{sat}_DB_{j:%Y-%m-%d}.png"; ts = pd.Timestamp(f"{j:%Y-%m-%d} {h:02d}:00")
        if not p.exists() or ts not in T:
            continue
        mo, mla, mlo, *_ = mg.lire(p, tab)
        g = RegularGridInterpolator((alat[:, 0], alon[0, :]), A[T.get_loc(ts)], bounds_error=False)
        LA, LO = np.meshgrid(mla, mlo, indexing="ij"); w = g((LA, LO)); q = np.isfinite(mo) & np.isfinite(w)
        if accm is None:
            accm, accw, n = np.zeros(mo.shape), np.zeros(mo.shape), np.zeros(mo.shape)
        accm[q] += mo[q]; accw[q] += w[q]; n[q] += 1
M_, W_ = np.where(n >= 3, accm / np.maximum(n, 1), np.nan), np.where(n >= 3, accw / np.maximum(n, 1), np.nan)
s = np.linspace(0, 1, 60); cl, co = BOD[0] + s * (NDJ[0] - BOD[0]), BOD[1] + s * (NDJ[1] - BOD[1])
coupe = lambda Z: pd.Series(RegularGridInterpolator((mla[::-1], mlo), Z[::-1], bounds_error=False, method="nearest")(np.c_[cl, co]))
cm, cw = coupe(M_), coupe(W_)
val["gradient_modis"] = float(cm.iloc[:6].mean() / cm.iloc[-6:].mean())
val["gradient_wrf"] = float(cw.iloc[:6].mean() / cw.iloc[-6:].mean())
res["3_gradient"] = val["gradient_wrf"] >= val["gradient_modis"] / 2

# 2 (suite). contraste Bodélé / Kanem vu par MODIS et par WRF, sur les mêmes pixels
LAg, LOg = np.meshgrid(mla, mlo, indexing="ij"); ok = np.isfinite(M_) & np.isfinite(W_)
boite = lambda z: ok & (LAg >= ZONES[z][0]) & (LAg <= ZONES[z][1]) & (LOg >= ZONES[z][2]) & (LOg <= ZONES[z][3])
val["contraste_modis"] = float(M_[boite("bodele")].mean() / M_[boite("kanem")].mean())
val["contraste_wrf"] = float(W_[boite("bodele")].mean() / W_[boite("kanem")].mean())
res["2_sources"] = 0.5 <= val["contraste_wrf"] / val["contraste_modis"] <= 2
res = dict(sorted(res.items()))

# 4. colonne au-dessus de N'Djamena
val["aod_ville_wrf_sur_modis"] = st["wrf_ndjamena_moy"] / st["modis_ndjamena_moy"]
res["4_colonne_ville"] = 0.5 <= val["aod_ville_wrf_sur_modis"] <= 2

# 5. sol
val["pm25_wrf_sur_mesure"] = st["wrf_pous_pm25_moy"] / st["obs_pm25_moy"]
res["5_sol"] = val["pm25_wrf_sur_mesure"] <= 1

# 6. temps
val["r_journalier"] = st["r_journalier"]
val["rapport_apresmidi_sur_moyen"] = (st["apresmidi_wrf"] / st["apresmidi_obs"]) / val["pm25_wrf_sur_mesure"]
res["6_temps"] = val["r_journalier"] >= 0.6 and val["rapport_apresmidi_sur_moyen"] <= 1.5

# 7. météo
val["biais_vent_m_s"], val["biais_t2_c"] = st["vent_biais"], st["t2_biais"]
res["7_meteo"] = abs(val["biais_vent_m_s"]) < 1

# 8. partage, seulement si tout passe
tout = all(res.values())
val["partage_autorise"] = tout
if tout:
    val["part_non_desertique_%"] = 100 * (1 - val["pm25_wrf_sur_mesure"])

lignes = [f"# Batterie d'évaluation — {nom} ({debut} → {fin})", "",
          f"Configuration : chem_opt={val['chem_opt']}, gas_drydep_opt={val['gas_drydep_opt']}, aer_ra_feedback={fb}, dust_veg={val['dust_veg']}", "",
          "| Critère | Règle (fixée le 04/12/2026) | Valeur | Résultat |", "|---|---|---|---|"]
montre = {"1_processus": f"dépôt médian {val['depot_median_cm_s']:.3f} cm/s ; émission max {val['emission_totale_g_m2_max']:.0f} g/m²"
                         + (f" ; optique interne max {val['optique_interne_max']:.3g}" if val["optique_interne_max"] is not None else " ; pas d'optique interne"),
          "2_sources": f"MODIS ×{val['contraste_modis']:.2f}, WRF ×{val['contraste_wrf']:.2f} (émission par m² Bodélé/Kanem ×{val['rapport_emission_bodele_kanem']:.2f})",
          "3_gradient": f"MODIS ÷{val['gradient_modis']:.2f}, WRF ÷{val['gradient_wrf']:.2f}",
          "4_colonne_ville": f"×{val['aod_ville_wrf_sur_modis']:.2f}",
          "5_sol": f"×{val['pm25_wrf_sur_mesure']:.2f}",
          "6_temps": f"r = {val['r_journalier']:.2f} ; après-midi / moyen = {val['rapport_apresmidi_sur_moyen']:.2f}",
          "7_meteo": f"vent {val['biais_vent_m_s']:+.2f} m/s ; T2 {val['biais_t2_c']:+.2f} °C"}
for k, regle in CRITERES.items():
    lignes.append(f"| {k} | {regle} | {montre[k]} | {'RÉUSSI' if res[k] else '**ÉCHEC**'} |")
lignes += ["", f"**Partage poussière / reste : {'autorisé' if tout else 'NON calculé (au moins un critère échoue : chercher d’abord une erreur de configuration)'}**"]
(run / "batterie.md").write_text("\n".join(lignes) + "\n")
(run / "batterie.json").write_text(json.dumps({"resultats": {k: bool(v) for k, v in res.items()}, "valeurs": val}, indent=1, ensure_ascii=False, default=float))
print("\n".join(lignes))
