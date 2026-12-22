"""Independent check of the clock of the PM2.5 series (22/12/2026). It uses two outside references that never change: sunset, and the visibility reported
at the airport (METAR, UTC). A series with a correct clock keeps the same offset all year; a jump of about 1 h shows a clock error.
  1) evening rise of PM2.5 (middle of the strongest rise of the median daily cycle, 15-21 UTC) minus sunset;
  2) lag between hourly changes of PM2.5 and of visibility. Times are taken as the END of the hour (AirNow raw + 1 h).
Series: OpenAQ raw, AirNow raw, and the merged series deposited in donnees/. Output: synthese/verifier_horloge.txt."""
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parents[2]; D = R / "donnees"; H = pd.Timedelta(hours=1); L = []
def propre(s): s.index = pd.DatetimeIndex(s.index).tz_localize(None) if s.index.tz is None else s.index.tz_convert(None); s = s[~s.index.duplicated()].sort_index(); return s[(s >= 0) & (s < 985)]
x = [l.rstrip("\n").split("|") for f in ("airnow_recup.txt", "airnow_recup3.txt", "airnow_recup4.txt") for l in open(D / "brut" / f) if "ABSENT" not in l and l.count("|") >= 8]
S = {"OpenAQ raw": propre(pd.read_csv(D / "brut/openaq_8553.csv", index_col=0, parse_dates=True).pm25.dropna()),
     "AirNow raw + 1 h": propre(pd.Series([float(l[-2]) for l in x], index=pd.to_datetime([l[-9] + " " + l[-8] for l in x], format="%m/%d/%y %H:%M") + H)),
     "merged": propre(pd.read_csv(D / "ambassade_pm25_finale.csv", index_col=0, parse_dates=True).pm25)}
m = pd.concat([pd.read_csv(f, low_memory=False, usecols=["DATE", "REPORT_TYPE", "VIS"]) for f in sorted((D / "isd/ndjamena_complet").glob("20*.csv"))]); m = m[m.REPORT_TYPE.str.strip().isin(["FM-15", "FM-16"])]
v = pd.to_numeric(m.VIS.str.split(",").str[0], errors="coerce"); v.index = pd.to_datetime(m.DATE); v = (v[v < 99999] / 1000).sort_index(); lv = np.log(v.clip(0.1, 10)).groupby(v.index.round("30min")).mean(); KS = np.arange(-3, 3.01, 0.5)
def retard(s):
    p = np.log(s.clip(lower=3)); p = (p - p.shift(1, freq="h")).dropna(); r = []
    for k in KS:
        c = p.index - H + k * H; dv = lv.reindex(c + 0.5 * H).values - lv.reindex(c - 0.5 * H).values; g = ~np.isnan(dv); r.append(np.corrcoef(p.values[g], dv[g])[0, 1] if g.sum() > 60 else np.nan)
    w = np.clip(-np.array(r), 0, None); w[w < 0.4 * np.nanmax(w)] = 0; return -np.nansum(w * KS) / np.nansum(w)
def coucher(j):   # sunset at N'Djamena, UTC
    d, f, b = np.deg2rad(23.44 * np.sin(2 * np.pi * (284 + j) / 365)), np.deg2rad(12.13), 2 * np.pi * (j - 81) / 364; e = 9.87 * np.sin(2 * b) - 7.53 * np.cos(b) - 1.5 * np.sin(b); return 12 - e / 60 - 15.03 / 15 + np.rad2deg(np.arccos(-np.tan(f) * np.tan(d))) / 15
def montee(s):
    c = np.log(s.clip(lower=3)).groupby(s.index.hour).median(); g = pd.Series({h: c.get(h, np.nan) - c.get(h - 1, np.nan) for h in range(16, 22)}).clip(lower=0); return (g * (g.index - 1.0)).sum() / g.sum() - np.mean([coucher(j) for j in s.index.dayofyear])
P = [("Nov 2020 - 27 Mar 2021", "2020-11-01", "2021-03-27"), ("29 Mar - 15 Jun 2021", "2021-03-29", "2021-06-15"), ("25 Sep - 30 Oct 2021", "2021-09-25", "2021-10-30"), ("Nov 2021 - 26 Mar 2022", "2021-11-01", "2022-03-26"), ("28 Mar - 15 Jun 2022", "2022-03-28", "2022-06-15"),
     ("15 Sep - 29 Oct 2022", "2022-09-15", "2022-10-29"), ("6 Nov 2022 - 11 Mar 2023", "2022-11-06", "2023-03-11"), ("12 Mar - 30 Apr 2023", "2023-03-12", "2023-04-30"), ("15 Sep - 28 Oct 2023 (clock uncertain)", "2023-09-15", "2023-10-28"), ("6 Nov 2023 - 17 Mar 2024", "2023-11-06", "2024-03-17"),
     ("24 Mar - 15 Jun 2024", "2024-03-24", "2024-06-15"), ("15 Sep - 2 Nov 2024", "2024-09-15", "2024-11-02"), ("4 Nov 2024 - 8 Mar 2025", "2024-11-04", "2025-03-08")]
L.append("hours ; evening rise of PM2.5 minus sunset | lag of PM2.5 behind visibility (both in hours; a constant value means a constant clock)")
for n, a, b in P:
    t = f"{n:40s}"
    for k, s in S.items(): z = s[a:b + " 23:00"]; t += f" | {k} " + (f"n={len(z):4d} {montee(z):+.2f} / {retard(z):+.2f}" if len(z) >= 400 else f"n={len(z):4d} too few    ")
    L.append(t)
txt = "\n".join(L); print(txt); (R / "synthese/verifier_horloge.txt").write_text(txt + "\n")
