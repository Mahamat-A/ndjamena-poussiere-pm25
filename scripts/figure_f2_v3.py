"""Figure F2 (18–31/03/2021) : BAM contre la poussière PM2.5 de WRF v2 et v3 (v3 ramenée à α_final par proportion) — 09/12/2026.
   figure_f2_v3.py  ->  synthese/fig_f2_v3_complet.png
"""
import glob, netCDF4, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
B = Path(__file__).resolve().parents[1]; ND = (12.1348, 15.0557); F = 0.72
def serie(run):
    rows = []
    for f in sorted(glob.glob(str(run / "wrfout_d02_*"))):
        try: d = netCDF4.Dataset(f)
        except OSError: continue                      # fichier en cours d'écriture
        with d:
            la, lo = d["XLAT"][0], d["XLONG"][0]; j, i = np.unravel_index(((la - ND[0]) ** 2 + (lo - ND[1]) ** 2).argmin(), la.shape)
            for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                P = d["P"][k, 0, j, i] + d["PB"][k, 0, j, i]; T = (d["T"][k, 0, j, i] + 300) * (P / 1e5) ** 0.2857
                rho = P / (287.0 * T * (1 + 0.61 * d["QVAPOR"][k, 0, j, i]))
                rows.append({"t": pd.Timestamp(t.replace("_", " "), tz="UTC"), "pm": F * float(d["DUST_1"][k, 0, j, i] * rho)})
    return pd.DataFrame(rows).drop_duplicates("t").set_index("t").pm
FAC = float((B / "synthese/alpha_final.txt").read_text().split()[0]) / float((B / "synthese/alpha_essai.txt").read_text().split()[0])
v3 = serie(B / "runs_v3/2020-21_poussiere/wrf") * FAC; v2 = serie(B / "runs_v2/2020-21_poussiere/wrf")
h = pd.read_csv(B / "runs_v2/2020-21_poussiere/wrf/analyse_2020-21_poussiere.csv", index_col=0, parse_dates=True)
df = pd.DataFrame({"obs": h.obs_pm25, "v2": v2, "v3": v3}).loc["2021-03-18":]
df = df[df.v3.notna()]
j = df.dropna(subset=["obs"]).resample("D").mean()
j["v2_%"] = 100 * j.v2 / j.obs; j["v3_%"] = 100 * j.v3 / j.obs
print(j.round(0).to_string())
m = df.dropna()
print(f"\nPériode {m.index[0]:%d/%m %Hh} – {m.index[-1]:%d/%m %Hh} UTC, {len(m)} h avec mesure")
print(f"Moyennes : BAM {m.obs.mean():.0f} | WRF v2 {m.v2.mean():.0f} ({100*m.v2.mean()/m.obs.mean():.0f} %) | WRF v3 α_final {m.v3.mean():.0f} ({100*m.v3.mean()/m.obs.mean():.0f} %)")
print(f"Corrélation horaire avec le BAM : v2 {m.obs.corr(m.v2):.2f} | v3 {m.obs.corr(m.v3):.2f} ; journalière : v2 {j.obs.corr(j.v2):.2f} | v3 {j.obs.corr(j.v3):.2f}")
fig, ax = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
ax[0].plot(df.index, df.obs, color="0.4", lw=1, label="BAM ambassade (PM2.5 total mesuré)")
ax[0].plot(df.index, df.v2, color="#d08c2a", lw=1.2, label="WRF v2 avant correction : poussière PM2.5 (aérodynamique)")
ax[0].plot(df.index, df.v3, color="#1f5fa8", lw=1.6, label="WRF v3 corrigé (α final, après recalage)")
ax[0].set_ylabel("µg/m³ (horaire)"); ax[0].legend(fontsize=8, loc="upper left"); ax[0].set_title("F2 (poussière, mars 2021), N'Djamena : v3 complète (14 jours)")
ax[1].bar(j.index - pd.Timedelta(hours=4), j["v2_%"], width=0.33, color="#d08c2a", label="v2")
ax[1].bar(j.index + pd.Timedelta(hours=4), j["v3_%"], width=0.33, color="#1f5fa8", label="v3 corrigé (α final)")
ax[1].axhspan(55, 80, color="0.85", zorder=0, label="fourchette observée, moyenne de toute F2 : 55–80 %")
ax[1].set_ylabel("poussière WRF / PM2.5 mesuré (%)"); ax[1].legend(fontsize=8, loc="upper left")
plt.tight_layout(); out = B / "synthese/fig_f2_v3_complet.png"; plt.savefig(out, dpi=110); print(out)
