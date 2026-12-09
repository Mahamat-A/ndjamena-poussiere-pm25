"""Diagnostic (e) : l'érodabilité EROD (Ginoux, WPS erod, 0,25°) distingue-t-elle Bodélé de la bande du trajet ?
Référence observée indépendante (non utilisée dans la batterie) : fréquence de poussière DENSE vue par SEVIRI Dust RGB
(EUMETView, même classement que seviri_frequence.py : R − G ≥ 70, R ≥ 160, B ≥ 150, hors nuages B < 120).
Limite : SEVIRI voit la poussière dense présente, pas l'émission ; la bande est sous le vent de Bodélé, donc sa fréquence
inclut de la poussière transportée → le rapport SEVIRI Bodélé/bande est plutôt une borne BASSE du rapport des émissions.
Comparé aux rapports d'émission hors ligne (comparer_schemas_hors_ligne.csv). Aucune nouvelle simulation.
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
from PIL import Image
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]; S = B / "donnees/seviri"
FEN = {"F1 propre 2020-21": ("2021-01-06", "2021-01-19"), "F2 poussière 2020-21": ("2021-03-18", "2021-03-31"),
       "F3 propre 2021-22": ("2021-12-19", "2022-01-01"), "F5 propre 2022-23": ("2022-12-09", "2022-12-22")}
REG = {"Bodélé": (16, 17.8, 16.5, 19), "Djourab": (17.8, 20, 17, 21), "bande du trajet": (14, 16.2, 16.2, 18), "Kanem": (13, 16, 14, 18)}
H, W = 660, 780; lat = 25 - (np.arange(H) + 0.5) * 22 / H; lon = 3 + (np.arange(W) + 0.5) * 26 / W; LA, LO = np.meshgrid(lat, lon, indexing="ij")
freq, L, rows = {}, [], []
for nom, (deb, fin) in FEN.items():
    fs = [f for f in sorted(glob.glob(str(S / "dust_*.png"))) if deb <= Path(f).name[5:15] <= fin and Path(f).name[16:18] in ("00", "03", "06", "09", "12", "15", "18", "21")]
    pous = np.zeros((H, W)); clair = np.zeros((H, W))
    lues = 0
    for f in fs:
        try:
            a = np.asarray(Image.open(f).convert("RGB")).astype(int)
        except OSError:                                   # image tronquée : écartée
            continue
        if a.shape[:2] != (H, W):
            continue
        lues += 1
        R_, G_, B_ = a[..., 0], a[..., 1], a[..., 2]; nuage = B_ < 120
        pous += (R_ - G_ >= 70) & (R_ >= 160) & (B_ >= 150) & ~nuage; clair += ~nuage
    F = np.where(clair >= 0.3 * max(lues, 1), 100 * pous / np.maximum(clair, 1), np.nan); freq[nom] = F
    r = {"fenetre": nom, "images": lues}
    for z, (p, q, x0, x1) in REG.items():
        r[z] = np.nanmean(F[(LA >= p) & (LA <= q) & (LO >= x0) & (LO <= x1)])
    rows.append(r)
S_ = pd.DataFrame(rows).set_index("fenetre")
with netCDF4.Dataset(B / "runs_v2/2021-22_propre/wrf/wrfinput_d01") as d:
    la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0]); E = np.asarray(d["EROD"][0]).sum(0); terre = np.asarray(d["XLAND"][0]) < 1.5
er = {z: np.median(E[terre & (la >= p) & (la <= q) & (lo >= x0) & (lo <= x1)]) for z, (p, q, x0, x1) in REG.items()}
C = pd.read_csv(B / "synthese/comparer_schemas_hors_ligne.csv")
L.append("Rapports Bodélé / région. SEVIRI = fréquence de poussière dense (%, toutes les 3 h) ; EROD = médiane ; schémas = émission par m² hors ligne.")
L.append(f"EROD seule : Bod/Djourab {er['Bodélé'] / er['Djourab']:.2f}  Bod/bande {er['Bodélé'] / er['bande du trajet']:.2f}  Bod/Kanem {er['Bodélé'] / er['Kanem']:.2f}")
for nom in FEN:
    s = S_.loc[nom]
    L.append(f"\n{nom} ({int(s.images)} images) — SEVIRI fréquence % : " + ", ".join(f"{z} {s[z]:.1f}" for z in REG))
    rat = lambda a, b: a / b if b > 0 else np.inf
    L.append(f"  {'SEVIRI (observé)':30s} Bod/Djou {rat(s['Bodélé'], s['Djourab']):6.2f}  Bod/bande {rat(s['Bodélé'], s['bande du trajet']):6.2f}  Bod/Kanem {rat(s['Bodélé'], s['Kanem']):6.2f}")
    for sch in ["WRF réel (TOT_EDUST)", "AFWA argile uniforme 0,10", "AFWA argile uniforme 0,20", "GOCART"]:
        c = C[(C.fenetre == nom) & (C.schema == sch)].iloc[0]
        L.append(f"  {sch:30s} Bod/Djou {c['Bodélé'] / c['Djourab']:6.2f}  Bod/bande {c['Bodélé'] / c['bande du trajet']:6.2f}  Bod/Kanem {c['Bodélé'] / c['Kanem']:6.2f}")
txt = "\n".join(L); print(txt); (B / "synthese/diag_erod.txt").write_text(txt + "\n")

fig, ax = plt.subplots(1, 3, figsize=(17, 5.4))
pc = ax[0].pcolormesh(lo, la, np.where(terre, E, np.nan), cmap="Oranges", vmin=0, vmax=1, shading="auto"); fig.colorbar(pc, ax=ax[0], shrink=0.8, label="EROD (somme des 3 classes)")
ax[0].set_title("a) Érodabilité EROD (Ginoux) utilisée par AFWA et GOCART")
Fm = np.nanmean(np.stack(list(freq.values())), 0); vmax = np.nanpercentile(Fm, 99.5)
pc = ax[1].pcolormesh(LO, LA, np.where(Fm >= vmax / 4, Fm, np.nan), cmap="Oranges", vmin=vmax / 4, vmax=vmax, shading="auto")
fig.colorbar(pc, ax=ax[1], shrink=0.8, label="% des images sans nuage (couleur ≥ ¼ du max)")
ax[1].set_title("b) Poussière dense vue par SEVIRI (F1, F2, F3, F5, toutes les 3 h)")
for a in ax[:2]:
    for z, (p, q, x0, x1) in REG.items():
        a.add_patch(plt.Rectangle((x0, p), x1 - x0, q - p, fill=False, ec="k", lw=0.9, ls="--")); a.text(x0 + 0.1, q + 0.15, z, fontsize=7.5)
    a.plot(15.05, 12.13, "k*", ms=9); a.set(xlim=(8, 26), ylim=(10, 23), xlabel="longitude", ylabel="latitude")
noms = ["SEVIRI (observé)", "EROD seule", "WRF réel (TOT_EDUST)", "AFWA argile uniforme 0,10", "GOCART"]
vals = [S_["Bodélé"].sum() / S_["bande du trajet"].sum(), er["Bodélé"] / er["bande du trajet"]] + \
       [C[C.schema == s]["Bodélé"].mean() / C[C.schema == s]["bande du trajet"].mean() for s in noms[2:]]
cols = ["#222222", "#9a9a9a", "#d4531a", "#2b6cb0", "#7b9e3a"]
ax[2].bar(range(5), vals, color=cols, edgecolor="white"); ax[2].axhline(2, color="k", ls="--", lw=0.9); ax[2].text(4.45, 2.05, "critère ×2", ha="right", fontsize=8)
for i, v in enumerate(vals): ax[2].text(i, v + 0.05, f"{v:.2f}", ha="center", fontsize=9)
ax[2].set_xticks(range(5), ["SEVIRI\n(observé)", "EROD\nseule", "AFWA\nactuel", "AFWA argile\nuniforme 0,10", "GOCART"], fontsize=8.5)
ax[2].set(title="c) Bodélé / bande du trajet (4 fenêtres ensemble)", ylabel="rapport"); ax[2].spines[["top", "right"]].set_visible(False)
fig.suptitle("Diagnostic (e) : l'érodabilité distingue-t-elle Bodélé de la bande du trajet ? (EROD contre SEVIRI)", fontsize=11.5)
out = B / "synthese/fig_diag_erod.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
