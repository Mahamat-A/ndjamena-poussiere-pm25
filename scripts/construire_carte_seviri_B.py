"""Carte des sources depuis SEVIRI — RÈGLE B (écrite le 08/12/2026 dans PLAN_SUITE.md AVANT son calcul), avec ses deux tests.
09 UTC seulement ; relief > 800 m → 0 ; lissage σ = 0,25° ; moyenne par maille ; w = F09 / médiane de F09 sur Bodélé, borné à [0,05 ; 1].
Tests : (1) stabilité entre 2020-22 et 2022-25 (poids médian bande et Kanem à moins d'un facteur 2) ;
        (2) vent : jours où le vent à Faya (06–09 UTC) < 4 m/s → F09 à Bodélé < 1/3 de sa moyenne.
Sorties si les deux tests passent : synthese/poids_erod_seviri_d01.npy / _d02.npy (la règle A est gardée en *_regleA.npy).
"""
import glob, shutil
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
from PIL import Image
from scipy.ndimage import gaussian_filter
from scipy.interpolate import RegularGridInterpolator
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]; S = B / "donnees/seviri_carte"
H, W = 660, 780; lat = 25 - (np.arange(H) + 0.5) * 22 / H; lon = 3 + (np.arange(W) + 0.5) * 26 / W; LA, LO = np.meshgrid(lat, lon, indexing="ij")
REG = {"Bodélé": (16, 17.8, 16.5, 19), "Djourab": (17.8, 20, 17, 21), "bande": (14, 16.2, 16.2, 18), "Kanem": (13, 16, 14, 18), "Mourdi": (15.5, 20, 21, 24), "Ténéré": (16, 20, 8, 14)}
fichiers = sorted(glob.glob(str(S / "dust_*_09.png")))
jour = lambda f: pd.Timestamp(Path(f).name[5:15])
images = {}
for f in fichiers:
    a = np.asarray(Image.open(f).convert("RGB")).astype(int); R, G, Bl = a[..., 0], a[..., 1], a[..., 2]; nu = Bl < 120
    images[jour(f)] = ((R - G >= 70) & (R >= 160) & (Bl >= 150) & ~nu, ~nu)
GR = {}
for dom in ("d01", "d02"):
    with netCDF4.Dataset(B / f"runs_v2/2021-22_propre/wrf/wrfinput_{dom}") as d:
        la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0]); hgt = np.asarray(d["HGT"][0]); erod = np.asarray(d["EROD"][0]).sum(0)
    gh = RegularGridInterpolator((la[:, 0], lo[0, :]), hgt, bounds_error=False, fill_value=0)
    GR[dom] = (la, lo, erod, gh((LA, LO)) > 800)


def carte(jours):
    p = sum(images[j][0] for j in jours).astype(float); c = sum(images[j][1] for j in jours).astype(float)
    F = np.where(c > 0.3 * len(jours), p / np.maximum(c, 1), 0.0); out = {}
    for dom, (la, lo, erod, haut) in GR.items():
        Fs = gaussian_filter(np.where(haut, 0.0, F), sigma=0.25 / (22 / H))
        dlat = abs(la[1, 0] - la[0, 0]); jj = np.abs(lat[:, None] - la[:, 0][None, :]).argmin(1); ii = np.abs(lon[:, None] - lo[0, :][None, :]).argmin(1)
        J, I = np.meshgrid(jj, ii, indexing="ij"); dedans = (LA >= la.min() - dlat) & (LA <= la.max() + dlat)
        s = np.zeros(la.shape); n = np.zeros(la.shape); np.add.at(s, (J[dedans], I[dedans]), Fs[dedans]); np.add.at(n, (J[dedans], I[dedans]), 1)
        out[dom] = np.where(n > 0, s / np.maximum(n, 1), 0.0)
    la, lo, erod, _ = GR["d01"]; p_, q_, a_, b_ = REG["Bodélé"]
    ref = np.median(out["d01"][(la >= p_) & (la <= q_) & (lo >= a_) & (lo <= b_) & (erod > 0)])
    return {dom: np.clip(v / ref, 0.05, 1.0) for dom, v in out.items()}, F, ref


def medianes(w):
    la, lo, erod, _ = GR["d01"]
    return {z: float(np.median(w["d01"][(la >= p) & (la <= q) & (lo >= a) & (lo <= b) & (erod > 0)])) for z, (p, q, a, b) in REG.items()}


tous = sorted(images); wB, F, ref = carte(tous); mB = medianes(wB)
L = [f"RÈGLE B : {len(tous)} images à 09 UTC ; médiane F09 Bodélé (référence) {100 * ref:.2f} %", "poids médians : " + ", ".join(f"{z} {v:.2f}" for z, v in mB.items())]
# test 1 : stabilité
h1 = [j for j in tous if j < pd.Timestamp("2022-06-01")]; h2 = [j for j in tous if j >= pd.Timestamp("2022-06-01")]
m1, m2 = medianes(carte(h1)[0]), medianes(carte(h2)[0])
ok1 = all(max(m1[z], m2[z]) / max(min(m1[z], m2[z]), 1e-9) < 2 for z in ("bande", "Kanem"))
L.append(f"\nTEST 1 stabilité ({len(h1)} / {len(h2)} images) : " + ", ".join(f"{z} {m1[z]:.2f} / {m2[z]:.2f}" for z in ("Bodélé", "bande", "Kanem", "Djourab")) + f" → {'RÉUSSI' if ok1 else 'ÉCHEC'}")
# test 2 : vent à Faya
fy = pd.concat([pd.read_csv(f, low_memory=False, usecols=lambda c: c in ("DATE", "WND")) for f in sorted((B / "donnees/isd/faya_complet").glob("20*.csv"))])
fy["t"] = pd.to_datetime(fy.DATE); w_ = fy.WND.astype(str).str.split(","); fy["v"] = pd.to_numeric(w_.str[3], errors="coerce") / 10; fy["q"] = w_.str[4]
fy = fy[(fy.v < 99) & fy.q.isin(["1", "5"]) & (fy.t.dt.hour >= 6) & (fy.t.dt.hour <= 9)]
vj = fy.groupby(fy.t.dt.normalize()).v.mean()
p_, q_, a_, b_ = REG["Bodélé"]; mb = (LA >= p_) & (LA <= q_) & (LO >= a_) & (LO <= b_)
fb = pd.Series({j: images[j][0][mb & images[j][1]].mean() if (mb & images[j][1]).sum() > 50 else np.nan for j in tous}).dropna()
commun = fb.index.intersection(vj.index); faible = commun[vj[commun] < 4]
r2 = fb[faible].mean() / fb[commun].mean() if len(faible) else np.nan; ok2 = bool(len(faible) >= 10 and r2 < 1 / 3)
L.append(f"TEST 2 vent : {len(commun)} jours avec vent à Faya ; {len(faible)} jours < 4 m/s ; F09 Bodélé ces jours-là / moyenne = {r2:.2f} → {'RÉUSSI' if ok2 else 'ÉCHEC'}"
         f" (jours ≥ 8 m/s : ×{fb[commun[vj[commun] >= 8]].mean() / fb[commun].mean():.2f})")
if ok1 and ok2:
    for dom in ("d01", "d02"):
        a_path = B / f"synthese/poids_erod_seviri_{dom}.npy"
        if a_path.exists() and not (B / f"synthese/poids_erod_seviri_{dom}_regleA.npy").exists():
            shutil.move(a_path, B / f"synthese/poids_erod_seviri_{dom}_regleA.npy")
        np.save(a_path, wB[dom])
    L.append("\n→ les deux tests passent : poids de la règle B enregistrés (règle A gardée en *_regleA.npy)")
else:
    for dom in ("d01", "d02"):
        p = B / f"synthese/poids_erod_seviri_{dom}.npy"
        if p.exists(): p.unlink()                                   # rien ne doit être appliqué
    L.append("\n→ au moins un test échoue : AUCUN poids enregistré, rien ne sera lancé")
txt = "\n".join(L); print(txt); (B / "synthese/carte_seviri_B.txt").write_text(txt + "\n")
la, lo, erod, _ = GR["d01"]
fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
for a, (Z, t) in zip(ax, ((erod, "a) EROD de Ginoux"), (wB["d01"], "b) Poids SEVIRI 09 UTC (règle B)"), (erod * wB["d01"], "c) EROD × w (règle B)"))):
    pc = a.pcolormesh(lo, la, np.where(Z > 0, Z, np.nan), cmap="Oranges", vmin=0, vmax=1, shading="auto"); fig.colorbar(pc, ax=a, shrink=0.8)
    for (p, q, x0, x1) in REG.values(): a.add_patch(plt.Rectangle((x0, p), x1 - x0, q - p, fill=False, ec="k", lw=0.7, ls="--"))
    a.plot(15.05, 12.13, "k*", ms=8); a.set(xlim=(8, 26), ylim=(10, 23), title=t)
fig.suptitle(f"Carte des sources, règle B : SEVIRI 09 UTC ({len(tous)} jours hors fenêtres) — tests : stabilité {'OK' if ok1 else 'ÉCHEC'}, vent {'OK' if ok2 else 'ÉCHEC'}", fontsize=11.5)
out = B / "synthese/fig_carte_seviri_B.png"; fig.tight_layout(); fig.savefig(out, dpi=105, bbox_inches="tight"); print(out)
