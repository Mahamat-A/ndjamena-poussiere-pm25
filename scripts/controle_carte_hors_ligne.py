"""[controle_carte_hors_ligne.py, 08/12/2026 : copie de comparer_schemas_hors_ligne.py avec la configuration v3 :
 β de l'article (LeGrand 2019) + EROD × poids SEVIRI ; écrit synthese/alpha_essai.txt (règle B)]
Comparaison HORS LIGNE des options de correction de la répartition des sources (08/12/2026), avant tout calcul WRF.
Météo : sorties d01 existantes (toutes les 3 h) des fenêtres F1, F2, F3, F5. Rien n'est relancé.
Schémas (formules recopiées du code WRF-Chem 4.7.1) :
  - AFWA tel quel (argile WRF) : chem/module_gocart_dust_afwa.F, source_dust ; constantes phys/module_data_gocart_dust.F
    → sert de VALIDATION du calcul hors ligne contre TOT_EDUST réellement calculé par WRF ;
  - AFWA argile uniforme 0,20 (option 1, valeur principale fixée d'avance : limite de validité de β) et 0,10 (sensibilité) ;
    sable ramené à min(sable, 1 − argile) pour garder un limon ≥ 0 ;
  - GOCART (option 2) : chem/module_gocart_dust.F (comme scripts/gocart_hors_ligne.py).
Critères fixés AVANT de regarder les résultats (PLAN_SUITE.md, 08/12) : émission moyenne par m²,
  Bodélé ≥ Djourab  ET  Bodélé ≥ 2 × la bande du trajet (14–16,2 N ; 16,2–18 E).
Les totaux ne comptent pas (la constante globale sera calée ensuite sur Bodélé) : seuls les rapports entre régions comptent.
"""
import glob
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

B = Path(__file__).resolve().parents[1]
RUNS = {"F1 propre 2020-21": (B / "runs_v2/2020-21_propre/wrf", "2021-01-06", "2021-01-19"),
        "F2 poussière 2020-21": (B / "runs_v2/2020-21_poussiere/wrf", "2021-03-18", "2021-03-31"),
        "F3 propre 2021-22": (B / "runs_v2/2021-22_propre/wrf", "2021-12-19", "2022-01-01"),
        "F5 propre 2022-23": (B / "tests/2022-23_propre_A300_veg/wrf", "2022-12-09", "2022-12-22")}
REG = {"Bodélé": (16, 17.8, 16.5, 19), "Djourab": (17.8, 20, 17, 21), "bande du trajet": (14, 16.2, 16.2, 18),
       "Kanem": (13, 16, 14, 18), "Mourdi": (15.5, 20, 21, 24), "Ténéré": (16, 20, 8, 14), "Nord > 20 N": (20, 25, 5, 28)}
POR = np.array([0.339, 0.421, 0.434, 0.476, 0.476, 0.439, 0.404, 0.464, 0.465, 0.406, 0.468, 0.468, 0.439, 1.000, 0.200, 0.421, 0.468, 0.200, 0.339])
# AFWA : 9 classes de saltation
REFF_S = np.array([0.71, 1.37, 2.63, 5.00, 9.50, 18.1, 34.5, 65.5, 125.]) * 1e-6
DEN_S = np.array([2500., 2650, 2650, 2650, 2650, 2650, 2650, 2650, 2650])
SPOINT = np.array([0, 1, 1, 1, 1, 1, 2, 2, 2]); FRAC_S = np.array([1., .2, .2, .2, .2, .2, .333, .333, .333])
# GOCART : 5 classes
DEN_G = np.array([2500., 2650., 2650., 2650., 2650.]) * 1e-3; DIAM_G = 2 * np.array([0.73e-6, 1.4e-6, 2.4e-6, 4.5e-6, 8.0e-6]) * 1e2
CLASSE_G = [2, 1, 1, 1, 1]; FRAC_G = [0.1, 0.25, 0.25, 0.25, 0.25]; CG = 0.8e-9
G0, GC = 9.81, 981.0


def u_seuil0(den_gcm3, diam_cm, rhoa_gcm3):                          # m/s (formule commune AFWA/GOCART, CGS)
    return 0.13e-2 * np.sqrt(den_gcm3 * GC * diam_cm / rhoa_gcm3) * np.sqrt(1 + 0.006 / den_gcm3 / GC / diam_cm ** 2.5) \
        / np.sqrt(1.928 * (1331.0 * diam_cm ** 1.56 + 0.38) ** 0.092 - 1.0)


def afwa(ust, smois, rho, erod, isl, clay, sand, ok, beta_const=None):
    massf = np.stack([clay, np.clip(1 - clay - sand, 0, None), sand])
    dsurf = np.stack([0.75 * massf[SPOINT[n]] * FRAC_S[n] / (DEN_S[n] * REFF_S[n]) for n in range(9)])
    dsrel = dsurf / dsurf.sum(0)
    gravsm = 100 * smois / ((1 - POR[np.clip(isl, 1, 19) - 1]) * (2.65 * (1 - clay) + 2.50 * clay))
    dry = 14.0 * clay ** 2 + 17.0 * clay
    beta = np.minimum(10 ** (13.6 * clay - 6.0), 5.25e-4) if beta_const is None else beta_const
    emit = np.zeros_like(ust)
    for n in range(9):
        u0 = u_seuil0(DEN_S[n] * 1e-3, 2 * REFF_S[n] * 1e2, rho * 1e-3)
        ut = np.where(gravsm > dry, u0 * np.sqrt(1 + 1.21 * np.clip(gravsm - dry, 0, None) ** 0.68), u0)
        salt = np.where((ust > ut) & (erod > 0) & ok, dsrel[n] * (rho / G0) * ust ** 3 * (1 + ut / np.maximum(ust, 1e-6)) * (1 - ut ** 2 / np.maximum(ust, 1e-6) ** 2), 0)
        emit += salt * erod * beta                                           # alpha = gamma = 1 (namelist par défaut)
    return emit                                                              # kg/m²/s


def gocart(w, smois, rho, erod3, isl, ok):
    gw = smois / POR[np.clip(isl, 1, 19) - 1]; F = np.zeros_like(w)
    for n in range(5):
        u0 = u_seuil0(DEN_G[n], DIAM_G[n], rho * 1e-3)
        ut = np.where(gw < 0.5, np.maximum(0, u0 * (1.2 + 0.2 * np.log10(np.maximum(1e-3, gw)))), 100.0)
        f = CG * FRAC_G[n] * erod3[CLASSE_G[n]] * w ** 2 * (w - ut); F += np.where(ok & (f > 0), f, 0)
    return F


rows, cartes = [], {}
for nom, (run, deb, fin) in RUNS.items():
    with netCDF4.Dataset(run / "wrfinput_d01") as d:
        la, lo = np.asarray(d["XLAT"][0]), np.asarray(d["XLONG"][0]); erod3 = np.asarray(d["EROD"][0])
        clay, sand = np.asarray(d["CLAYFRAC"][0]), np.asarray(d["SANDFRAC"][0]); isl = np.asarray(d["ISLTYP"][0]).astype(int)
        terre = np.asarray(d["XLAND"][0]) < 1.5
    sol_ok = terre & ~np.isin(isl, [15, 16, 18])
    cas = {"AFWA argile WRF (validation)": (clay, sand), "AFWA argile uniforme 0,20": (np.full_like(clay, 0.2), np.minimum(sand, 0.8)),
           "AFWA argile uniforme 0,10": (np.full_like(clay, 0.1), np.minimum(sand, 0.9))}
    W = np.load(B / "synthese/poids_erod_seviri_d01.npy")
    E = {k: np.zeros(la.shape) for k in ["AFWA argile WRF (validation)", "AFWA β de l'article (LeGrand 2019)", "v3 : β article + EROD SEVIRI"]}
    cas = {"AFWA argile WRF (validation)": (clay, sand)}
    fs = sorted(glob.glob(str(run / "wrfout_d01_*")))
    for f in fs:
        if not (deb <= Path(f).name[11:21] <= fin):
            continue
        with netCDF4.Dataset(f) as d:
            for k in range(d["UST"].shape[0]):
                ust = np.asarray(d["UST"][k], float); sm = np.asarray(d["SMOIS"][k, 0], float); veg = np.asarray(d["VEGFRA"][k], float)
                P = np.asarray(d["P"][k, 0] + d["PB"][k, 0], float); th = np.asarray(d["T"][k, 0], float) + 300
                Tk = th * (P / 1e5) ** 0.2857; rho = P / (287.0 * Tk * (1 + 0.61 * np.asarray(d["QVAPOR"][k, 0], float)))
                ok = sol_ok & (np.asarray(d["SNOWH"][k]) <= 0.01)
                erod_afwa = erod3.sum(0) * (veg < 5.0)                           # dust_veg = 1
                for c, (cl, sa) in cas.items():
                    E[c] += afwa(ust, sm, rho, erod_afwa, isl, cl, sa, ok) * 3 * 3600 * 1e3   # g/m² sur 3 h
                # β comme décrit par LeGrand et al. 2019 (10^(0,134·argile − 6), argile en fraction ≈ 1e-6 constant) ; argile WRF gardée ailleurs
                E["AFWA β de l'article (LeGrand 2019)"] += afwa(ust, sm, rho, erod_afwa, isl, clay, sand, ok, beta_const=10 ** (0.134 * clay - 6.0)) * 3 * 3600 * 1e3
                w = np.hypot(np.asarray(d["U10"][k], float), np.asarray(d["V10"][k], float))
                E["v3 : β article + EROD SEVIRI"] += afwa(ust, sm, rho, erod_afwa * W, isl, clay, sand, ok, beta_const=10 ** (0.134 * clay - 6.0)) * 3 * 3600 * 1e3
    f0 = [f for f in fs if Path(f).name[11:21] == deb][0]; f1 = [f for f in fs if Path(f).name[11:21] > fin]
    with netCDF4.Dataset(f0) as a:
        e0 = np.asarray(a["TOT_EDUST"][0], float)
    with netCDF4.Dataset(f1[0] if f1 else fs[-1]) as b:
        e1 = np.asarray(b["TOT_EDUST"][0 if f1 else -1], float)
    E["WRF réel (TOT_EDUST)"] = (e1 - e0) * 1e3
    ref = E["WRF réel (TOT_EDUST)"]; val = E["AFWA argile WRF (validation)"]; m = terre & ((ref > 0) | (val > 0))
    r_val = np.corrcoef(np.log1p(ref[m]), np.log1p(val[m]))[0, 1]
    cartes[nom] = (la, lo, E)
    for sch, X in E.items():
        moy = {z: X[(la >= p) & (la <= q) & (lo >= a) & (lo <= b)].mean() for z, (p, q, a, b) in REG.items()}
        rows.append({"fenetre": nom, "schema": sch, **moy, "total": X[terre].sum(), "r_validation": r_val})
D = pd.DataFrame(rows); D.to_csv(B / "synthese/controle_carte_hors_ligne.csv", index=False)
g2 = D[D.fenetre == "F2 poussière 2020-21"].set_index("schema")
a_essai = g2.loc["AFWA argile WRF (validation)", "total"] / g2.loc["v3 : β article + EROD SEVIRI", "total"]
(B / "synthese/alpha_essai.txt").write_text(f"{a_essai:.6g}\n# émission hors ligne F2 : ancienne / v3 (règle B)\n"); print("α_essai =", a_essai)

L = ["Comparaison hors ligne des schémas d'émission (météo WRF existante, toutes les 3 h). Émission moyenne par m² sur 14 jours.",
     "Critères fixés d'avance : Bodélé ≥ Djourab ET Bodélé ≥ 2 × bande du trajet.\n"]
for nom, g in D.groupby("fenetre", sort=False):
    L.append(f"{nom}  (validation : corrélation spatiale log AFWA hors ligne / WRF réel = {g.r_validation.iloc[0]:.2f})")
    L.append(f"  {'schéma':32s} {'Bod/Djou':>8s} {'Bod/bande':>9s} {'Bod/Kanem':>9s} {'part Bodélé':>11s}  critères")
    for _, r in g.iterrows():
        tb = r["Bodélé"] * 1  # g/m²
        c1, c2 = r["Bodélé"] >= r["Djourab"], r["Bodélé"] >= 2 * r["bande du trajet"]
        L.append(f"  {r.schema:32s} {r['Bodélé'] / r['Djourab']:8.2f} {r['Bodélé'] / r['bande du trajet']:9.2f} {r['Bodélé'] / r['Kanem']:9.2f} "
                 f"{'':>11s}  {'OUI' if c1 else 'non'} / {'OUI' if c2 else 'non'}")
txt = "\n".join(L); print(txt); (B / "synthese/controle_carte_hors_ligne.txt").write_text(txt + "\n")

ordre = ["WRF réel (TOT_EDUST)", "AFWA argile WRF (validation)", "AFWA β de l'article (LeGrand 2019)", "v3 : β article + EROD SEVIRI"]
fig, ax = plt.subplots(len(cartes), 4, figsize=(17, 3.9 * len(cartes)))
for i, (nom, (la, lo, E)) in enumerate(cartes.items()):
    for j, sch in enumerate(ordre):
        X = E[sch]; vmax = np.nanpercentile(X[X > 0], 99.5) if (X > 0).any() else 1
        a = ax[i, j]; a.pcolormesh(lo, la, np.where(X >= vmax / 4, X, np.nan), cmap="Oranges", vmin=vmax / 4, vmax=vmax, shading="auto")
        a.contour(lo, la, X / vmax, [0.05], colors="0.45", linewidths=0.6)
        for z, (p, q, x0, x1) in REG.items():
            if z in ("Bodélé", "Djourab", "bande du trajet"):
                a.add_patch(plt.Rectangle((x0, p), x1 - x0, q - p, fill=False, ec="k", lw=0.9, ls="--"))
        a.plot(15.05, 12.13, "k*", ms=8); a.set(xlim=(8, 26), ylim=(10, 23)); a.tick_params(labelsize=7)
        if i == 0: a.set_title(sch, fontsize=10)
        if j == 0: a.set_ylabel(nom, fontsize=9.5)
fig.suptitle("Où chaque schéma fait-il émettre ? (couleur : ≥ ¼ du maximum de chaque carte ; trait gris : 5 % du maximum ; "
             "boîtes : Bodélé, Djourab, bande du trajet)", fontsize=11)
out = B / "synthese/fig_controle_carte.png"; fig.tight_layout(); fig.savefig(out, dpi=95, bbox_inches="tight"); print(out)
