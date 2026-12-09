"""WRF-Chem face aux METAR de l'aéroport de N'Djamena (FTTJ, 12,134° N, 15,034° E), maille d02 la plus proche.

Grandeurs : vent à 10 m (force, direction), température et point de rosée à 2 m, visibilité.
Visibilité WRF = visibilité due à la seule poussière désertique, formule du diagnostic VIS_DUST d'AFWA
(chem/module_gocart_dust_afwa.F : 3,912 / extinction, extinction = Σ c_n × DUST_n × ρ), calculée de la même façon
pour GOCART ; plafonnée à 10 km comme le METAR (9999 / CAVOK). La visibilité observée dépend de TOUTES les particules
(poussière désertique, poussière locale, fumées) et de l'humidité : WRF « poussière seule » doit donc voir plus loin.
Visibilité METAR lue dans le texte brut (mètres), pas dans la colonne convertie en miles.

  metar_wrf.py DOSSIER_RUN [DOSSIER_RUN ...]  ->  DOSSIER_RUN/metar_wrf_d02.csv
"""
import os
import glob, re, sys
from pathlib import Path
import numpy as np, pandas as pd, netCDF4

FTTJ = (12.1337, 15.0340)
METAR = Path(os.path.expanduser("~/WRF_RUNS/ndjamena_fenetres/donnees/analyse_mesures/metar_fttj.csv"))
C_VIS = [1.470e-6, 7.877e-7, 4.623e-7, 2.429e-7, 1.387e-7]   # m⁻¹ par µg/m³, VIS_DUST d'AFWA


def vis_metar(txt):
    if not isinstance(txt, str):
        return np.nan
    if "CAVOK" in txt:
        return 10000.0
    m = re.search(r"KT\s+(?:\d{3}V\d{3}\s+)?(\d{4})(?:NDV)?\s", txt)
    return min(float(m.group(1)), 10000.0) if m else np.nan


def metar():
    m = pd.read_csv(METAR, na_values="M", low_memory=False, parse_dates=["valid"]).set_index("valid")
    m.index = m.index.tz_localize("UTC")
    o = pd.DataFrame({"vent10": m.sknt * 0.5144, "dir10": m.drct, "t2": (m.tmpf - 32) / 1.8, "td2": (m.dwpf - 32) / 1.8,
                      "vis": m.metar.map(vis_metar), "temps_present": m.wxcodes})
    return o[~o.index.duplicated()]


def wrf(run):
    lignes = []
    for f in sorted(glob.glob(str(Path(run) / "wrfout_d02_*"))):
        with netCDF4.Dataset(f) as d:
            la, lo = d["XLAT"][0], d["XLONG"][0]
            j, i = np.unravel_index(((la - FTTJ[0]) ** 2 + (lo - FTTJ[1]) ** 2).argmin(), la.shape)
            for k, t in enumerate(["".join(x.astype(str)) for x in d["Times"][:]]):
                P = d["P"][k, 0, j, i] + d["PB"][k, 0, j, i]; T = (d["T"][k, 0, j, i] + 300) * (P / 1e5) ** 0.2857
                rho = P / (287.0 * T * (1 + 0.61 * d["QVAPOR"][k, 0, j, i]))
                ext = sum(C_VIS[n] * d[f"DUST_{n + 1}"][k, 0, j, i] for n in range(5)) * rho
                u, v = float(d["U10"][k, j, i]), float(d["V10"][k, j, i])
                q, ps = float(d["Q2"][k, j, i]), float(d["PSFC"][k, j, i])
                e = q * ps / (0.622 + q) / 100.0                                     # hPa
                td = 243.5 * np.log(e / 6.112) / (17.67 - np.log(e / 6.112))
                lignes.append({"t": pd.Timestamp(t.replace("_", " "), tz="UTC"), "vent10": np.hypot(u, v),
                               "dir10": (270 - np.degrees(np.arctan2(v, u))) % 360, "t2": float(d["T2"][k, j, i]) - 273.15,
                               "td2": td, "vis": min(3.912 / ext, 10000.0) if ext > 0 else 10000.0})
    s = pd.DataFrame(lignes).drop_duplicates("t").set_index("t")
    s.to_csv(Path(run) / "metar_wrf_d02.csv")
    return s


def scores(w, o):
    d = pd.concat({"w": w, "o": o}, axis=1).dropna()
    return {"n": len(d), "biais": d.w.mean() - d.o.mean(), "rmse": np.sqrt(((d.w - d.o) ** 2).mean()), "r": d.w.corr(d.o)}


def ecart_dir(a, b):
    return (a - b + 180) % 360 - 180


if __name__ == "__main__":
    o = metar()
    for run in sys.argv[1:]:
        w = wrf(run)
        oo = o.reindex(w.index)
        print(Path(run).name)
        for v in ["vent10", "t2", "td2"]:
            print(f"  {v:7s}", {k: round(x, 2) for k, x in scores(w[v], oo[v]).items()})
        dd = ecart_dir(w.dir10, oo.dir10).dropna()
        print(f"  dir10   écart moyen {dd.mean():+.0f}°, écart absolu moyen {dd.abs().mean():.0f}° (n={len(dd)})")
