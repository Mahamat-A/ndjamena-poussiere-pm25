"""SEVIRI Dust RGB (fenêtre 5, toutes les heures) : où et combien de fois voit-on de la poussière DENSE ? (04/12/2026)
+ comparaison avec WRF (test 1, chem_opt=300 + dépôt) aux mêmes heures, et visibilité / temps présent NOAA ISD (10 fenêtres).

Classement des couleurs du Dust RGB (étalonné sur 5 images, panache de Bodélé du 10/12/2022) :
  poussière dense : R − G ≥ 70, R ≥ 160, B ≥ 150 (rose-magenta) ; nuage épais : B < 120 (rouge-brun à noir).
  LIMITE : le Dust RGB ne voit que la poussière dense (AOD ≳ 0,5–1) ; un voile léger est invisible.
WRF : AOD poussière (recalculée, d01) > 0,8 aux heures communes (toutes les 3 h), hors pixels nuageux SEVIRI.
ISD : codes de temps présent poussière/sable (06, 07, 08, 09, 30–35) et visibilité ≤ 5 km.
Sorties : ../synthese/fig_seviri_frequence.png, ../synthese/seviri_frequence.csv, ../synthese/isd_poussiere.csv
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4, matplotlib
from PIL import Image
from scipy.interpolate import RegularGridInterpolator
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap

RAC = Path(__file__).resolve().parent.parent; OUT = RAC / "synthese"; S = RAC / "donnees/seviri"
TEST = RAC / "tests/2022-23_propre_A300/wrf"
BOD = (17.0, 18.0); NDJ = (12.13, 15.05)
AXES = {"N'Djamena": NDJ, "lac Tchad": (13.3, 14.0), "Niger oriental": (14.0, 11.0)}
ZONES = {"Bodélé": (16.3, 17.7, 16.5, 19.0), "Kanem": (13.5, 15.5, 14.5, 16.5), "N'Djamena ±0,5°": (11.6, 12.6, 14.5, 15.5)}

fichiers = sorted(glob.glob(str(S / "dust_2022-12-*.png")))
fichiers = [f for f in fichiers if "2022-12-09" <= Path(f).name[5:15] <= "2022-12-22"]
im0 = np.asarray(Image.open(fichiers[0]).convert("RGB")); H, W = im0.shape[:2]
lat = 25 - (np.arange(H) + 0.5) * 22 / H; lon = 3 + (np.arange(W) + 0.5) * 26 / W
LA, LO = np.meshgrid(lat, lon, indexing="ij")
pous = np.zeros((H, W)); clair = np.zeros((H, W)); n = 0
serie = []
with netCDF4.Dataset(TEST / "aod_poussiere_d01.nc") as d:
    T = pd.to_datetime(d["temps"][:], unit="h", origin="2000-01-01"); A = d["aod_poussiere_550"][:]; wl, wo = d["lat"][:], d["lon"][:]
wpous = np.zeros((H, W)); wclair = np.zeros((H, W))
spous = np.zeros((H, W)); sclair3 = np.zeros((H, W))
for f in fichiers:
    a = np.asarray(Image.open(f).convert("RGB")).astype(int); R, G, B = a[..., 0], a[..., 1], a[..., 2]
    nuage = B < 120; dust = (R - G >= 70) & (R >= 160) & (B >= 150) & ~nuage
    pous += dust; clair += ~nuage; n += 1
    ts = pd.Timestamp(Path(f).name[5:15] + " " + Path(f).name[16:18] + ":00")
    r = {"t": ts}
    for z, (p, q, rr, s) in ZONES.items():
        m = (LA >= p) & (LA <= q) & (LO >= rr) & (LO <= s)
        r[f"seviri_{z}"] = dust[m & ~nuage].mean() if (m & ~nuage).sum() > 20 else np.nan
    serie.append(r)
    if ts in T:
        g = RegularGridInterpolator((wl[:, 0], wo[0, :]), A[T.get_loc(ts)], bounds_error=False)
        w = g((LA, LO)); ok = ~nuage & np.isfinite(w)
        wpous += (w > 0.8) & ok; wclair += ok; spous += dust & ok; sclair3 += ok
Fs = 100 * pous / np.maximum(clair, 1); Fs[clair < 50] = np.nan
Fs3 = 100 * spous / np.maximum(sclair3, 1); Fw = 100 * wpous / np.maximum(wclair, 1)
Fs3[sclair3 < 20] = np.nan; Fw[wclair < 20] = np.nan
serie = pd.DataFrame(serie).set_index("t")

lignes = []
for z, (p, q, rr, s) in ZONES.items():
    m = (LA >= p) & (LA <= q) & (LO >= rr) & (LO <= s)
    lignes.append({"zone": z, "seviri_toutes_heures_%": np.nanmean(Fs[m]), "seviri_heures_wrf_%": np.nanmean(Fs3[m]), "wrf_aod>0.8_%": np.nanmean(Fw[m])})
for ax, fin in AXES.items():
    s = np.linspace(0, 1, 60); cl, co = BOD[0] + s * (fin[0] - BOD[0]), BOD[1] + s * (fin[1] - BOD[1])
    for nomF, F in [("seviri", Fs3), ("wrf", Fw)]:
        v = RegularGridInterpolator((lat[::-1], lon), F[::-1], bounds_error=False, method="nearest")(np.c_[cl, co])
        lignes.append({"zone": f"axe {ax} ({nomF})", "debut_%": np.nanmean(v[:6]), "milieu_%": np.nanmean(v[27:33]), "fin_%": np.nanmean(v[-6:])})
tab = pd.DataFrame(lignes); tab.to_csv(OUT / "seviri_frequence.csv", index=False, float_format="%.1f")
pd.set_option("display.width", 200); print(tab.round(1).to_string(index=False))
print("heures avec poussière dense SEVIRI au-dessus de N'Djamena (≥ 10 % des pixels clairs) :",
      int((serie["seviri_N'Djamena ±0,5°"] >= 0.1).sum()), "sur", int(serie["seviri_N'Djamena ±0,5°"].notna().sum()))

# ISD : temps présent et visibilité, 10 fenêtres
fen = pd.read_csv(RAC / "fenetres.csv"); CODES = {"06", "07", "08", "09", "30", "31", "32", "33", "34", "35"}
iv = []
for f in fen.itertuples():
    nom = f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}"
    for st in ("faya", "ndjamena"):
        d = pd.read_csv(RAC / f"donnees/isd/isd_{st}_{nom}.csv", low_memory=False)
        if d.empty:
            continue
        d["t"] = pd.to_datetime(d.DATE); d = d[(d.t >= f.debut) & (d.t < pd.Timestamp(f.fin) + pd.Timedelta(days=1))]
        mw = d.MW1.astype(str).str[:2]; vis = pd.to_numeric(d.VIS.astype(str).str.split(",").str[0], errors="coerce")
        vis = vis.where(vis < 999999)
        iv.append({"fenetre": nom, "station": st, "obs_temps_present": int(d.MW1.notna().sum()),
                   "poussiere_%": 100 * mw.isin(CODES).sum() / max(len(d), 1),   # sur TOUTES les observations (MW1 n'est écrit que s'il y a un phénomène)
                   "brume_05_%": 100 * (mw == "05").sum() / max(len(d), 1),
                   "vis_mediane_km": vis.median() / 1000, "vis_le_5km_%": 100 * (vis <= 5000).mean()})
iv = pd.DataFrame(iv); iv.to_csv(OUT / "isd_poussiere.csv", index=False, float_format="%.1f"); print(iv.round(1).to_string(index=False))

# figure
plt.rcParams.update({"font.size": 9.5})
bornes = [2, 5, 10, 20, 30, 50, 75]
cm = ListedColormap(plt.get_cmap("RdPu")(np.linspace(0.15, 0.95, len(bornes) - 1))); cm.set_under((1, 1, 1, 0)); cm.set_over(plt.get_cmap("RdPu")(1.0))
fig, ax = plt.subplots(1, 4, figsize=(21, 4.9), gridspec_kw={"width_ratios": [1, 1, 1, 1.15]})
for a, F, tit in [(ax[0], Fs, "a) SEVIRI : poussière dense, toutes les heures"), (ax[1], Fs3, "b) SEVIRI, aux heures de WRF (toutes les 3 h)"),
                  (ax[2], Fw, "c) WRF (test 1) : AOD poussière > 0,8, mêmes heures")]:
    im = a.pcolormesh(lon, lat, F, cmap=cm, norm=BoundaryNorm(bornes, cm.N), shading="nearest")
    for (y, x), mk, nm in [(NDJ, "k*", "N'Djamena"), (BOD, "k^", "Bodélé")]:
        a.plot(x, y, mk, ms=8); a.annotate(nm, (x, y), xytext=(4, 4), textcoords="offset points", fontsize=8)
    for fin in AXES.values():
        a.plot([BOD[1], fin[1]], [BOD[0], fin[0]], "k--", lw=0.7)
    a.set(xlim=(8, 24), ylim=(8, 22), title=tit + "\n9–22 déc. 2022, % des heures en ciel clair"); a.set_aspect("equal")
    fig.colorbar(im, ax=a, shrink=0.8, extend="max", label="% du temps")
a = ax[3]; x = np.arange(len(fen)); w = 0.38
for k, (st, c) in enumerate([("faya", "#c0622b"), ("ndjamena", "#222222")]):
    s = iv[iv.station == st].set_index("fenetre")
    noms = [f"{f.saison}_{'poussiere' if f.type.startswith('pous') else 'propre'}" for f in fen.itertuples()]
    a.bar(x + (k - 0.5) * w, [s.loc[nm, "vis_le_5km_%"] if nm in s.index else np.nan for nm in noms], w, color=c,
          label="Faya-Largeau (près de Bodélé)" if st == "faya" else "N'Djamena")
a.set_xticks(x); a.set_xticklabels([nm.replace("_", "\n") for nm in noms], fontsize=7.5)
a.set(ylabel="% des observations avec visibilité ≤ 5 km", title="d) Visibilité observée au sol (NOAA ISD)\n(Faya : pas d'observation la nuit)")
a.legend(frameon=False, fontsize=8); a.spines[["top", "right"]].set_visible(False)
fig.suptitle("La poussière dense vue par SEVIRI, par WRF et par les observateurs au sol — fenêtre 5 (cartes) et 10 fenêtres (d)", y=1.02, fontsize=11.5)
fig.tight_layout(); fig.savefig(OUT / "fig_seviri_frequence.png", dpi=110, bbox_inches="tight"); print(OUT / "fig_seviri_frequence.png")
