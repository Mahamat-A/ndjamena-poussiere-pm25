"""One figure for the desert share (report, Section 4.5): the middle of the observed range, and how far it moves.
The middle is not a measurement: it is the value whose largest possible error, inside the range, is the smallest.
Added on 22/12/2026, when the range was already known. Reads synthese/fourchette_v3_jours.csv and fourchette_observee_v3.txt
(run fourchette_observee_v3.py first). Output: synthese/chiffre_unique.txt"""
import re
from pathlib import Path
import numpy as np, pandas as pd
S = Path(__file__).resolve().parents[1] / "synthese"
J = pd.read_csv(S / "fourchette_v3_jours.csv", index_col=0, parse_dates=True)
def bornes(x): return 100 * x.desert_bas.sum() / x.pm.sum(), 100 * x.desert_haut.sum() / x.pm.sum()
b, h = bornes(J); L = [f"range {b:.1f}-{h:.1f} % ; middle {(b + h) / 2:.1f} % ; distance to each limit {(h - b) / 2:.1f} points"]
t = (S / "fourchette_observee_v3.txt").read_text(); bas, haut = t.split("LOWER BOUND, other choices")[1].split("UPPER BOUND, other choices")
v = lambda s: [float(x) for l in s.split("\n") if ">= 8 km" not in l for x in re.findall(r"([\d.]+) %\s*$", l)]   # 8 km left out, as in Section 4.3
B, H = [b] + v(bas), [h] + v(haut); M = [(x + y) / 2 for x in B for y in H]
L.append(f"with the other choices of Section 4.3 and 4.4, all pairs ({len(B)} lower x {len(H)} upper) : middle {min(M):.1f} to {max(M):.1f} % ; limits {min(B):.1f} to {max(H):.1f} %")
g = np.array([[x.desert_bas.sum(), x.desert_haut.sum(), x.pm.sum()] for _, x in J.groupby(J.index.to_period("M"))]); r = np.random.default_rng(1)
T = [50 * (s[0] + s[1]) / s[2] for s in (g[r.integers(0, len(g), len(g))].sum(0) for _ in range(3000))]; q = np.percentile(T, [2.5, 97.5])
L.append(f"95 % interval of the middle (whole months drawn at random, {len(g)} months) : {q[0]:.0f}-{q[1]:.0f} %")
L.append("by month : " + " ; ".join(f"{pd.Timestamp(2000, k, 1):%b} {sum(bornes(J[J.index.month == k])) / 2:.0f} %" for k in (11, 12, 1, 2, 3)))
an = J.index.year - (J.index.month < 8); L.append("by season : " + " ; ".join(f"{k}-{(k + 1) % 100} {sum(bornes(x)) / 2:.0f} %" for k, x in J.groupby(an)))
print("\n".join(L)); (S / "chiffre_unique.txt").write_text("\n".join(L) + "\n")
