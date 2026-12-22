"""Report v2.0, criteria 1 to 9 for the five runs, with the corrected observations and one definition of the dust PM2.5 (22/12/2026).
  - criteria 1, 2, 3 and 7 do not use the PM2.5 monitor: values of batterie_evaluation.py (runs analysed again on 13/12 with the corrected optics);
  - criteria 4, 5, 6 and 8 are computed here: PM2.5 = f x rho.DUST_1 (0.57 / 0.72 / 0.86), same hours as the monitor (storm hours kept as in fourchette_observee_v3.py),
    AOD over N'Djamena at the MODIS passes (analyse_fenetre.modis); v3 rescaled from dust_alpha 368.705 to synthese/alpha_final_kok.txt;
  - criterion 9: observed range of synthese/fourchette_v3_jours.csv.
Output: synthese/criteres_rapport_v2.txt. Not in the repository: WRF-Chem outputs and MODIS images."""
import glob, json, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
B = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(B / "scripts")); F = (0.57, 0.72, 0.86); H = pd.Timedelta(hours=1); ND = (12.1348, 15.0557)
AL = float((B / "synthese/alpha_final_kok.txt").read_text().split()[0]) / 368.705
W = [("F1 v2", "runs_v2/2020-21_propre/wrf", "2021-01-06", "2021-01-19", 1), ("F2 v2", "runs_v2/2020-21_poussiere/wrf", "2021-03-18", "2021-03-31", 1),
     ("F3 v2", "runs_v2/2021-22_propre/wrf", "2021-12-19", "2022-01-01", 1), ("F5 v2", "tests/2022-23_propre_A300_veg/wrf", "2022-12-09", "2022-12-22", 1),
     ("F2 v3", "runs_v3/2020-21_poussiere/wrf", "2021-03-18", "2021-03-31", AL)]
def obs():
    a = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True); a = a[~a.index.duplicated()]; a.index = a.index.tz_convert(None)
    m = pd.concat([pd.read_csv(f, low_memory=False, usecols=["DATE", "VIS"]) for f in sorted((B / "donnees/isd/ndjamena_complet").glob("20*.csv"))])
    v = pd.to_numeric(m.VIS.astype(str).str.split(",").str[0], errors="coerce") / 1000; vis = pd.Series(v.values, index=pd.to_datetime(m.DATE)).sort_index(); vis = vis[vis < 999]
    return a[np.array([(q == 0) or bool((q & 13) > 0 and (vis[t - H:t + H] <= 5).any()) for t, q in zip(a.index, a.qc)])].pm25
def un(x):
    import analyse_fenetre as af
    n, r, d0, d1, k = x; R = []
    for f in sorted(glob.glob(str(B / r / "wrfout_d02_*"))):
        if not str(pd.Timestamp(d0) - 24 * H)[:10] <= Path(f).name[11:21] <= d1: continue
        with netCDF4.Dataset(f) as d:
            la, lo = d["XLAT"][0], d["XLONG"][0]; j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape); s = (slice(None), 0, j, i)
            p = d["P"][s] + d["PB"][s]; T = (d["T"][s] + 300) * (p / 1e5) ** 0.2857; c = d["DUST_1"][s] * p / (287.0 * T * (1 + 0.61 * d["QVAPOR"][s]))
            R += [(pd.Timestamp("".join(t.astype(str)).replace("_", " ")), float(y)) for t, y in zip(d["Times"][:], c)]
    s = pd.DataFrame(R, columns=["t", "w"]).drop_duplicates("t").set_index("t").w * k; s = pd.concat([s, obs()], axis=1, keys=["w", "o"])[d0:d1].dropna(); j = s.resample("D").mean().dropna()
    b = json.loads((B / r / "batterie.json").read_text()); b = b.get("valeurs", b); md = af.modis(B / r, pd.date_range(d0, d1)); md = md[md.zone == "ndjamena"]; J = md.t.dt.tz_convert(None).dt.normalize()
    ap = s[s.index.hour.isin([12, 13, 14, 15])]; ra = [f * s.w.sum() / s.o.sum() for f in F]; g = pd.read_csv(B / "synthese/fourchette_v3_jours.csv", index_col=0, parse_dates=True)[d0:d1]
    lo_, hi_ = g.desert_bas.sum() / g.pm.sum(), g.desert_haut.sum() / g.pm.sum(); q = j.o <= j.o.median(); D = {"n": n, "json": b, "c4": k * md.wrf.mean() / md.modis.mean(), "modis": md.modis.mean(), "c5": ra, "r": j.w.corr(j.o), "ap": (ap.w.sum() / ap.o.sum()) / (s.w.sum() / s.o.sum()), "obs": (lo_, hi_), "k": k}
    for nom, z in (("calmes", q), ("poussiéreux", ~q)):
        m = md[J.isin(j.index[z])]; D[nom] = (int(z.sum()), j.o[z].mean(), 0.72 * j.w[z].mean(), 0.72 * j.w[z].mean() / j.o[z].mean(), len(m), k * m.wrf.mean() / m.modis.mean())
    return D
if __name__ == "__main__":
    ok = lambda t: "passed" if t else "FAILED"; L = ["Criteria of Section 5.5, corrected observations, dust PM2.5 = 0.57 / 0.72 / 0.86 x rho.DUST_1 (22/12/2026)"]
    RES = [un(x) for x in W]   # one process at a time
    for D in RES:
        b, n = D["json"], D["n"]; L.append(f"\n{n}")
        L.append(f"  1 processes : deposition {b['depot_median_cm_s']:.3f} cm/s, largest emission {b['emission_totale_g_m2_max'] * D['k']:.0f} g/m2 -> {ok(b['depot_median_cm_s'] > 0 and b['emission_totale_g_m2_max'] > 0)}")
        L.append(f"  2 Bodele/Kanem AOD contrast : model {b['contraste_wrf']:.2f}, MODIS {b['contraste_modis']:.2f} -> {ok(0.5 <= b['contraste_wrf'] / b['contraste_modis'] <= 2)}")
        L.append(f"  3 decrease of AOD to N'Djamena : model /{b['gradient_wrf']:.1f}, MODIS /{b['gradient_modis']:.1f} -> {ok(b['gradient_wrf'] >= b['gradient_modis'] / 2)}")
        L.append(f"  4 column over N'Djamena at the MODIS passes : x{D['c4']:.2f} (MODIS {D['modis']:.2f}) -> {ok(0.5 <= D['c4'] <= 2)}")
        L.append("  5 dust / total measured PM2.5 : " + " / ".join(f"{y:.2f}" for y in D["c5"]) + f" -> {ok(D['c5'][1] <= 1)} (central), {ok(D['c5'][2] <= 1)} (high)")
        L.append(f"  6 daily r = {D['r']:.2f} ; ratio of the afternoon (12-15 UTC) / mean ratio = {D['ap']:.2f} -> {ok(D['r'] >= 0.6 and D['ap'] <= 1.5)}")
        L.append(f"  7 10 m wind bias {b['biais_vent_m_s']:+.2f} m/s -> {ok(abs(b['biais_vent_m_s']) < 1)}"); bon = True
        for nom, en in (("calmes", "lowest"), ("poussiéreux", "highest")):
            u = D[nom]; t = u[3] <= 1 and (u[4] < 3 or 0.5 <= u[5] <= 2); bon &= t; L.append(f"  8 days with the {en} PM2.5 ({u[0]} d) : measured {u[1]:.0f}, model {u[2]:.0f}, ratio {u[3]:.2f} ; column x{u[5]:.2f} MODIS ({u[4]} passes) -> {ok(t)}")
        L.append(f"  8 no compensation -> {ok(bon)}"); lo, hi = D["obs"]; L.append(f"  9 observed range {100 * lo:.0f}-{100 * hi:.0f} %, model {100 * D['c5'][0]:.0f}-{100 * D['c5'][2]:.0f} % -> {ok(D['c5'][2] >= lo and D['c5'][0] <= hi)} (overlap)")
    txt = "\n".join(L); print(txt); (B / "synthese/criteres_rapport_v2.txt").write_text(txt + "\n")
