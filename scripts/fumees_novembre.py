"""Are the November "dust" days really dust days? CAMS aerosol species at N'Djamena, with the day classes of version 3 (22/12/2026).
Classes: synthese/fourchette_v3_jours.csv (dust at midday / other days). Smoke = organic matter + black carbon AOD; CAMS cannot tell bushfires
from urban combustion. Description only: the rule written on 11/12 (test_fumees.py) used the older classes.
Input: donnees/cams_point/cams_eac4_especes_jour.csv (daily means, made here from the CAMS EAC4 files if they are present). Output: synthese/fumees_novembre.txt."""
import glob
from pathlib import Path
import numpy as np, pandas as pd
B = Path(__file__).resolve().parents[1]; C = B / "donnees/cams_point/cams_eac4_especes_jour.csv"; V = {"om": "omaod550", "bc": "bcaod550", "sulphate": "suaod550", "sea_salt": "ssaod550", "dust": "duaod550", "total": "aod550"}
nc = sorted(glob.glob(str(B / "donnees/cams_fumees/cams_eac4_especes_*.nc")))
if nc and not C.exists():
    import netCDF4
    X = []
    for f in nc:
        with netCDF4.Dataset(f) as d:
            t = pd.DatetimeIndex(pd.to_datetime(netCDF4.num2date(d["valid_time"][:], d["valid_time"].units).astype(str))); X.append(pd.DataFrame({k: np.asarray(d[v][:]).reshape(len(t), -1).mean(1) for k, v in V.items()}, index=t))
    X = pd.concat(X); C.parent.mkdir(exist_ok=True); X[~X.index.duplicated()].sort_index().resample("D").mean().dropna().round(5).to_csv(C, index_label="day_utc")
X = pd.read_csv(C, index_col=0, parse_dates=True); X["smoke"] = X.om + X.bc; J = pd.read_csv(B / "synthese/fourchette_v3_jours.csv", index_col=0, parse_dates=True); D = J.join(X, how="inner"); L = [f"CAMS EAC4 species at N'Djamena, day classes of version 3 ; {len(D)} days"]
for nom, z in (("November", D.index.month == 11), ("December-March", D.index.month != 11)):
    a, b = D[z & D.poussiere], D[z & ~D.poussiere]
    for s, f in (("medians", "median"), ("means", "mean")):
        m, n = getattr(a, f)(numeric_only=True), getattr(b, f)(numeric_only=True); e = m.total - n.total
        L.append(f"{nom}, {s} : dust days ({len(a)}) total {m.total:.3f}, dust {m.dust:.3f}, smoke {m.smoke:.3f} ; other days ({len(b)}) total {n.total:.3f}, dust {n.dust:.3f}, smoke {n.smoke:.3f} ; extra {e:+.3f}, of which smoke {100 * (m.smoke - n.smoke) / e:.0f} %, dust {100 * (m.dust - n.dust) / e:.0f} %")
    L.append(f"   {nom} : smoke in the total AOD of the dust days {100 * a.smoke.sum() / a.total.sum():.0f} %")
txt = "\n".join(L); print(txt); (B / "synthese/fumees_novembre.txt").write_text(txt + "\n")
