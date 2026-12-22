"""Observed range of the desert share of PM2.5 in N'Djamena, without any model (version 3 of the calculation, 22/12/2026).
Rule written in PLAN_SUITE.md on 22/12/2026, AFTER an audit had shown that 195 of the 468 "dust days" of version 2 rested only on morning or evening
reports, when local pollution also lowers visibility. Each limit rests on an assumption about local pollution (report, Section 4.1).
  valid day   : at least 18 hourly PM2.5 values (UTC day) and 6 METAR between 06 and 18 UTC, November to March ;
  LOWER bound : dust day = dust reported (codes 05-09, 30-35) or METAR visibility <= 5 km without rain, between 09 and 16 UTC ;
                local level = median daily PM2.5 of all OTHER days within 15 days (at least 3, else same month of any year) ;
                desert dust = PM2.5 minus local level on dust days (never below 0), and 0 on the other days ;
  UPPER bound : local floor = monthly median of (daily mean - 10th percentile of the day) on days clear from 06 to 18 UTC (no dust or haze code 04-09, 30-35,
                METAR visibility >= 6 km) ; desert dust = daily mean minus this floor (never below 0), on every day.
  share = sum of desert dust / sum of PM2.5. Flagged hours (ceiling, isolated peak, invalid in the 2021 file) are kept if a report within 1 hour gives <= 5 km.
Outputs: synthese/fourchette_observee_v3.txt, synthese/fourchette_v3_jours.csv. Version 2 is in archive_v1/scripts/fourchette_observee_v2.py."""
from pathlib import Path
import numpy as np, pandas as pd
B = Path(__file__).resolve().parents[1]; H = pd.Timedelta(hours=1); D15 = 15
FEN = {"F1": ("2021-01-06", "2021-01-19"), "F2": ("2021-03-18", "2021-03-31"), "F3": ("2021-12-19", "2022-01-01"), "F5": ("2022-12-09", "2022-12-22")}
POUS = {5, 6, 7, 8, 9, 30, 31, 32, 33, 34, 35}; BRUME = POUS | {4}
num = lambda s: pd.to_numeric(s.astype(str).str.split(",").str[0], errors="coerce")
m = pd.concat([pd.read_csv(f, low_memory=False, usecols=["DATE", "VIS", "MW1", "MW2", "REPORT_TYPE"]) for f in sorted((B / "donnees/isd/ndjamena_complet").glob("20*.csv"))])
m.index = pd.to_datetime(m.DATE); m = m.sort_index(); met = (m.REPORT_TYPE == "FM-15").values; w1, w2 = num(m.MW1), num(m.MW2); v = num(m.VIS) / 1000; v = v.where(v < 999)
vm = v.where(met); pluie = w1.between(40, 99) & ~w1.isin(POUS - {5}); h = m.index.hour; J = m.index.normalize()
def par_jour(x, a, b): k = (h >= a) & (h <= b); return x[k].groupby(J[k])
def indice(a, b, metar_seuls=False):   # dust seen between a and b UTC
    c = w1.isin(POUS) | w2.isin(POUS); c = c & met if metar_seuls else c; return par_jour(c | ((vm <= 5) & ~pluie), a, b).any()
def clair(a, b, S, metar_seuls=False):  # clear from a to b UTC
    c = w1.isin(BRUME) | w2.isin(BRUME); c = c & met if metar_seuls else c; return ~par_jour(c, a, b).any() & (par_jour(vm, a, b).min() >= S)
a0 = pd.read_csv(B / "donnees/ambassade_pm25_finale.csv", index_col=0, parse_dates=True); a0.index = a0.index.tz_convert(None); vt = v.dropna()
conf = np.array([bool(q & 13) and bool((vt[t - H:t + H] <= 5).any()) for t, q in zip(a0.index, a0.qc)])
def jours(garder=True):
    a = a0[(a0.qc == 0) | conf].pm25 if garder else a0[a0.qc == 0].pm25; r = a.clip(upper=985).resample("D")
    d = pd.DataFrame({"pm": r.mean(), "n": r.count(), "p10": r.quantile(0.10)}); d["n_metar"] = par_jour(vm, 6, 18).count().reindex(d.index)
    return d[d.index.month.isin([11, 12, 1, 2, 3]) & (d.n >= 18) & (d.n_metar >= 6)].copy()
def basse(d, pous, ref=None, stat="median", k=1.0, ecrete=True):
    p = pous.reindex(d.index, fill_value=False).astype(bool); r = ~p if ref is None else ref.reindex(d.index, fill_value=False).astype(bool); L = []
    for t in d.index:
        c = d.pm[r & (abs((d.index - t).days) <= D15)]; c = c if len(c) >= 3 else d.pm[r & (d.index.month == t.month)]; L.append(getattr(c, stat)())
    loc = pd.Series(L, index=d.index); e = d.pm - k * loc; e = e.clip(lower=0) if ecrete else e; return p, loc, e.where(p, 0.0)
def haute(d, cl, stat="median"):
    c = cl.reindex(d.index, fill_value=False).astype(bool); x = (d.pm - d.p10)[c]; g = x.groupby(x.index.month); pl = g.agg(stat).where(g.count() >= 3).reindex([11, 12, 1, 2, 3]).fillna(getattr(x, stat)())
    f = pd.Series(d.index.month.map(pl), index=d.index); return c, f, (d.pm - f).clip(lower=0)
part = lambda z, d: 100 * z.sum() / d.pm.sum()
if __name__ == "__main__":
    d = jours(); midi, toute = indice(9, 16), indice(6, 18); cl6 = clair(6, 18, 6); d["poussiere"], d["local"], d["desert_bas"] = basse(d, midi); d["clair"], d["plancher"], d["desert_haut"] = haute(d, cl6)
    d["matin_soir_seul"] = toute.reindex(d.index).astype(bool) & ~d.poussiere; d.round(3).to_csv(B / "synthese/fourchette_v3_jours.csv", index_label="jour")
    L = ["Desert share of PM2.5 in N'Djamena, observations only, November-March 2020-2025 (version 3, 22/12/2026)", f"valid days {len(d)} ; dust days at midday {int(d.poussiere.sum())} ; other days {int((~d.poussiere).sum())}, of which dust reported only in the morning or evening {int(d.matin_soir_seul.sum())} ; clear all day {int(d.clair.sum())}",
         f"mean PM2.5 : dust days {d.pm[d.poussiere].mean():.0f}, other days {d.pm[~d.poussiere].mean():.0f}, clear all day {d.pm[d.clair].mean():.0f} ; local level {d.local.min():.0f}-{d.local.max():.0f} (on dust days {d.local[d.poussiere].min():.0f}-{d.local[d.poussiere].max():.0f}) ; floor {d.plancher.min():.0f}-{d.plancher.max():.0f} µg/m3", f"days whose local level comes from the same month of all years : {sum(int(((~d.poussiere) & (abs((d.index - t).days) <= D15)).sum() < 3) for t in d.index)}", ""]
    b = lambda x: f"{part(x.desert_bas, x):.0f}-{part(x.desert_haut, x):.0f} %"
    L.append(f"RANGE : {part(d.desert_bas, d):.1f}-{part(d.desert_haut, d):.1f} %")
    L.append("months : " + " ; ".join(f"{n} {b(d[d.index.month == k])}" for k, n in ((11, "Nov"), (12, "Dec"), (1, "Jan"), (2, "Feb"), (3, "Mar"))))
    L.append("seasons : " + " ; ".join(f"{s}-{str(s + 1)[2:]} {b(x)} ({len(x)} d)" for s in range(2020, 2025) for x in [d[f"{s}-11-01":f"{s + 1}-03-31"]]))
    L.append("windows : " + " ; ".join(f"{n} {b(d[p:q])} ({len(d[p:q])} d, {int(d[p:q].poussiere.sum())} dust)" for n, (p, q) in FEN.items()))
    dq = jours(False); q_ = pd.DataFrame({"pm": dq.pm, "desert_bas": basse(dq, midi)[2], "desert_haut": haute(dq, cl6)[2], "poussiere": basse(dq, midi)[0]})
    L.append("windows, flagged storm hours left out : " + " ; ".join(f"{n} {b(q_[p:q])} ({len(q_[p:q])} d, {int(q_[p:q].poussiere.sum())} dust)" for n, (p, q) in FEN.items()))
    rng = np.random.default_rng(0); bl = [x for _, x in d.groupby(d.index.to_period("M"))]; R = np.array([[part(z.desert_bas, z), part(z.desert_haut, z)] for _ in range(3000) for z in [pd.concat([bl[i] for i in rng.integers(0, len(bl), len(bl))])]])
    L.append(f"95 % intervals (whole months drawn at random, {len(bl)} months, local level fixed) : lower {np.percentile(R[:, 0], 2.5):.0f}-{np.percentile(R[:, 0], 97.5):.0f}, upper {np.percentile(R[:, 1], 2.5):.0f}-{np.percentile(R[:, 1], 97.5):.0f}")
    L += ["", "LOWER BOUND, other choices"]; aj = lambda n, z, dd=d: L.append(f"  {n:<78s} {part(z, dd):.1f} %")
    for x, y in ((8, 16), (10, 16), (9, 15), (12, 15), (6, 16), (6, 18)): aj(f"dust seen between {x:02d} and {y:02d} UTC", basse(d, indice(x, y))[2])
    aj("dust seen between 06 and 18 UTC, local level from days clear all day (version 2)", basse(d, toute, cl6)[2]); aj("local level from days clear all day", basse(d, midi, cl6)[2]); aj("METAR reports only (in practice, visibility <= 5 km)", basse(d, indice(9, 16, True))[2])
    aj("mean instead of median for the local level", basse(d, midi, stat="mean")[2]); aj("mean, and negative excesses kept", basse(d, midi, stat="mean", ecrete=False)[2]); aj("flagged storm hours left out", basse(dq, midi)[2], dq)
    for k in (0.75, 1.1, 1.25): aj(f"local level x {k} on dust days", basse(d, midi, k=k)[2])
    L += ["", "UPPER BOUND, other choices"]
    nj = lambda c: "/".join(str(int(x)) for x in c.reindex(d.index, fill_value=False).groupby(d.index.month).sum().reindex([11, 12, 1, 2, 3]))
    for S_ in (7, 8): aj(f"clear days: visibility >= {S_} km (clear days Nov/Dec/Jan/Feb/Mar: {nj(clair(6, 18, S_))})", haute(d, clair(6, 18, S_))[2])
    aj("codes from METAR only", haute(d, clair(6, 18, 6, True))[2]); aj("codes from METAR only, >= 7 km", haute(d, clair(6, 18, 7, True))[2])
    for x, y in ((5, 17), (6, 16), (0, 23)): aj(f"clear from {x:02d} to {y:02d} UTC", haute(d, clair(x, y, 6))[2])
    for x, y in ((5, 17), (6, 16)): aj(f"clear from {x:02d} to {y:02d} UTC, visibility >= 7 km", haute(d, clair(x, y, 7))[2])
    aj("floor from all days without dust at midday", haute(d, ~midi)[2]); aj("mean instead of median", haute(d, cl6, "mean")[2]); aj("flagged storm hours left out", haute(dq, cl6)[2], dq)
    txt = "\n".join(L); print(txt); (B / "synthese/fourchette_observee_v3.txt").write_text(txt + "\n")
