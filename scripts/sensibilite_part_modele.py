"""How much does the simulated dust share of March 2021 (window F2, configuration v3) depend on defensible choices? (22/12/2026, after the audit)
The dust tracers are passive (no feedback, no dust in the initial state or at the boundaries): every choice below is an exact rescaling of the same run.
 1) scaling of the emission: MODIS total AOD (reference); MODIS total AOD x dust fraction of the AOD in CAMS; CAMS dust AOD;
 2) size: AFWA gives to its five size bins the distribution of Kok (2011) computed at ONE diameter per bin (values hard-coded in the scheme).
    Integrated over the bins, the same distribution gives 2.5 times less mass to the finest bin. The bins are reweighted, and the run rescaled on MODIS;
 3) PM2.5: fraction of the finest bin below 2.5 um aerodynamic (0.57 / 0.72 / 0.86).
 4) where and when the model is right or wrong: WRF / MODIS by region; dust column over N'Djamena by hour; position of the plume.
Output: synthese/sensibilite_part_modele.txt. Not in the repository: WRF-Chem outputs, MODIS images (NASA GIBS), CAMS fields."""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4
from scipy.special import erf
from scipy.integrate import quad
from scipy.interpolate import RegularGridInterpolator as RGI
B = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(B / "scripts")); import modis_gibs as mg
RUN = B / "runs_v3/2020-21_poussiere/wrf"; F = (0.57, 0.72, 0.86); ND = (12.1348, 15.0557); L = []; AL = 343.452 / 368.705
kok = lambda D: D / 12.62 * (1 + erf(np.log(D / 3.4) / (np.sqrt(2) * np.log(3.0)))) * np.exp(-(D / 12) ** 3)   # dV/dlnD, D in um
E, R = np.array([0.2, 2, 3.6, 6, 12, 20]), np.array([1.46, 2.8, 4.8, 9.0, 16.0]); un = kok(R) * np.log(E[1:] / E[:-1]); un /= un.sum()
it = np.array([quad(lambda x: kok(np.exp(x)), np.log(a), np.log(b))[0] for a, b in zip(E[:-1], E[1:])]); it /= it.sum(); W = it / un
L.append("mass fractions of the 5 bins : one point per bin (AFWA) " + " ".join(f"{x:.4f}" for x in un) + " ; integrated " + " ".join(f"{x:.4f}" for x in it) + f" ; finest bin x{un[0] / it[0]:.2f}")
MEE = np.array([1.327, 0.459, 0.268, 0.145, 0.085])   # m2/g, 550 nm, Kok (2011) inside each bin: aod_poussiere.py
col, t1 = {}, {}
for f in sorted(glob.glob(str(RUN / "wrfout_d01_2021-03-*"))):
    if not "2021-03-17" <= f[-19:-9] <= "2021-04-01": continue
    with netCDF4.Dataset(f) as d:
        d.set_auto_mask(False); la, lo = d["XLAT"][0][:, 0], d["XLONG"][0][0]
        for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
            t = pd.Timestamp(t.replace("_", " "))
            if not pd.Timestamp("2021-03-18") <= t < pd.Timestamp("2021-04-01"): continue
            p = d["P"][k] + d["PB"][k]; T = (d["T"][k] + 300) * (p / 1e5) ** 0.2857; m = p / (287 * T * (1 + 0.61 * d["QVAPOR"][k])) * np.diff((d["PH"][k] + d["PHB"][k]) / 9.81, axis=0) * 1e-6
            col[t] = np.stack([(d[f"DUST_{n}"][k] * m).sum(0) for n in range(1, 6)], -1) * AL
c = netCDF4.Dataset(B / "donnees/cams_domaine/cams_eac4_domaine_F2.nc"); ct = pd.DatetimeIndex(pd.to_datetime(netCDF4.num2date(c["valid_time"][:], c["valid_time"].units).astype(str))); cla, clo = np.asarray(c["latitude"][:]), np.asarray(c["longitude"][:]); s = np.argsort(cla)
tab = mg.table(); n = None
for j in pd.date_range("2021-03-18", "2021-03-31"):
    for sat, h in (("Terra", 9), ("Aqua", 12)):
        f = mg.DOS / f"{sat}_DB_{j:%Y-%m-%d}.png"; ts = j + pd.Timedelta(hours=h)
        if not f.exists() or ts not in col: continue
        mo, mla, mlo, *_ = mg.lire(f, tab); LA, LO = np.meshgrid(mla, mlo, indexing="ij"); w = RGI((la, lo), col[ts], bounds_error=False, fill_value=np.nan)((LA, LO)); i = ct.get_loc(ts)
        du, to = [RGI((cla[s], clo), np.asarray(c[v][i])[s], bounds_error=False, fill_value=np.nan)((LA, LO)) for v in ("duaod550", "aod550")]; q = np.isfinite(mo) & np.isfinite(w[..., 0]) & np.isfinite(du)
        if n is None: n, sm, sd, st, sw = np.zeros(mo.shape), np.zeros(mo.shape), np.zeros(mo.shape), np.zeros(mo.shape), np.zeros(w.shape)
        n[q] += 1; sm[q] += mo[q]; sd[q] += du[q]; st[q] += to[q]; sw[q] += w[q]
bo = lambda a, b, x, y: (LA >= a) & (LA <= b) & (LO >= x) & (LO <= y) & (n >= 3)
Z = bo(13, 20, 10, 24) & ~bo(10.6, 13.6, 13.5, 16.5); N = n[Z].sum(); mod, dus, tot, wr, wk = sm[Z].sum() / N, sd[Z].sum() / N, st[Z].sum() / N, (sw[Z] @ MEE).sum() / N, (sw[Z] @ (MEE * W)).sum() / N
L.append(f"scaling area (13-20 N, 10-24 E, N'Djamena left out), same pixels and passes ({int(Z.sum())} pixels) : MODIS AOD {mod:.3f} ; CAMS total {tot:.3f}, dust {dus:.3f} ({100 * dus / tot:.0f} %) ; WRF dust v3 {wr:.3f}, with reweighted bins {wk:.3f}")
L.append(f"MODIS / CAMS total AOD {mod / tot:.2f} ; MODIS total / CAMS dust {mod / dus:.2f}")
x = pd.read_csv(B / "synthese/serie_f2_v3.csv", index_col=0, parse_dates=True).dropna(); P = x.poussiere_v3.mean() / 0.72 / x.pm25_mesure.mean()
for nom, k in (("reference: MODIS total AOD", 1.0), ("MODIS AOD x dust fraction of CAMS", dus / tot), ("CAMS dust AOD (alpha_final_kok.txt)", 0.5336 / 0.9315), ("size bins reweighted, then MODIS total AOD", W[0] * mod / wk)):
    L.append(f"  share of PM2.5, {nom:<44s} {100 * P * k * F[0]:.0f} / {100 * P * k * F[1]:.0f} / {100 * P * k * F[2]:.0f} %")
for nom, z in (("Bodele 16-17.8 N, 16.5-19 E", bo(16, 17.8, 16.5, 19)), ("north of Faya 17.8-20 N, 17-21 E", bo(17.8, 20, 17, 21)), ("east 13-20 N, 20-24 E", bo(13, 20, 20, 24)), ("west 13-18 N, 10-14 E", bo(13, 18, 10, 14))):
    L.append(f"  WRF dust AOD / MODIS AOD, {nom:<34s} {(sw[z] @ MEE).sum() / sm[z].sum():.2f} (MODIS {sm[z].sum() / n[z].sum():.2f})")
jj, ii = np.abs(la - ND[0]).argmin(), np.abs(lo - ND[1]).argmin(); A = pd.Series({t: float(v[jj, ii] @ MEE) for t, v in col.items()}); K = pd.Series(np.asarray(c["duaod550"][:, np.abs(cla - 12.1).argmin(), np.abs(clo - 15).argmin()]), index=ct); K = K[~K.index.duplicated()]
for nom, a, b in (("14 days", "2021-03-18", "2021-03-31"), ("storm 24-30 March", "2021-03-24", "2021-03-30")):
    y = pd.concat([A, K], axis=1, keys=["w", "c"])[a:b].dropna(); pa = y.index.hour.isin([9, 12]); L.append(f"dust AOD over N'Djamena, {nom} : WRF {y.w.mean():.2f}, CAMS {y.c.mean():.2f} (all hours, x{y.w.mean() / y.c.mean():.1f}) ; at 09 and 12 UTC WRF {y.w[pa].mean():.2f}, CAMS {y.c[pa].mean():.2f} (x{y.w[pa].mean() / y.c[pa].mean():.1f}) ; 21-03 UTC WRF {y.w[y.index.hour.isin([21, 0, 3])].mean():.2f}, CAMS {y.c[y.index.hour.isin([21, 0, 3])].mean():.2f}")
S1 = {}
for f in sorted(glob.glob(str(RUN / "wrfout_d02_2021-03-*"))):
    if not "2021-03-23" <= f[-19:-9] <= "2021-03-31": continue
    with netCDF4.Dataset(f) as d:
        d.set_auto_mask(False); a2, o2 = d["XLAT"][0], d["XLONG"][0]
        for k, t in enumerate(["".join(z.astype(str)) for z in d["Times"][:]]):
            t = pd.Timestamp(t.replace("_", " "))
            if pd.Timestamp("2021-03-24") <= t < pd.Timestamp("2021-03-31"): p = d["P"][k, 0] + d["PB"][k, 0]; T = (d["T"][k, 0] + 300) * (p / 1e5) ** 0.2857; S1[t] = 0.72 * AL * d["DUST_1"][k, 0] * p / (287 * T * (1 + 0.61 * d["QVAPOR"][k, 0]))
M = np.mean([v for v in S1.values()], 0); dist = np.hypot((a2 - ND[0]) * 111.2, (o2 - ND[1]) * 111.2 * np.cos(np.radians(12.13))); L.append(f"storm mean, dust PM2.5 of v3 : at the monitor {M.flat[dist.argmin()]:.0f} ; within 50 km {M[dist <= 50].min():.0f}-{M[dist <= 50].max():.0f} ; within 100 km {M[dist <= 100].min():.0f}-{M[dist <= 100].max():.0f} ug/m3")
G = pd.Series({t: float(v.flat[dist.argmin()]) for t, v in S1.items()}); C1 = A["2021-03-24":"2021-03-30"]; nu = lambda y: y[(y.index.hour >= 21) | (y.index.hour <= 4)].mean() / y[(y.index.hour >= 13) & (y.index.hour <= 15)].mean(); G3 = G.reindex(C1.index).dropna(); L.append(f"night (21-04 UTC) / afternoon (13-15 UTC), storm days : dust at the ground x{nu(G3):.1f}, whole column x{nu(C1):.1f}")
txt = "\n".join(L); print(txt); (B / "synthese/sensibilite_part_modele.txt").write_text(txt + "\n")
