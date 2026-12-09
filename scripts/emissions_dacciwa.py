"""Émissions humaines DACCIWA2 (ECCAD, Keita et al. 2021 ; année 2018, la plus récente) pour WRF-Chem GOCART (chem_opt=300, emiss_opt=6).

Sorties (io_style_emissions=1) : wrfchemi_00z_d0N et wrfchemi_12z_d0N, 12 heures chacune (00–11 et 12–23 UTC), répétées chaque jour.
Variables (emiss_opt=6, chem/emissions_driver.F) :
  E_BC, E_OC, E_PM_25, E_PM_10 en µg m⁻² s⁻¹ ; E_SO2, E_SULF en mol km⁻² h⁻¹.
  E_PM_25 = E_PM_10 = 0 (DACCIWA2 ne donne pas de PM « autres ») ; E_SULF = 0 (pas de sulfate primaire dans l'inventaire).

Année : DACCIWA2 n'est distribué que jusqu'en 2018 (ECCAD, vérifié le 01/12/2026 : formulaire et série temporelle bornés
à 2010–2018 ; aucune version publique plus récente trouvée). Option retenue : 2018 prolongé jusqu'à l'année de la fenêtre avec la
croissance annuelle propre à DACCIWA2 entre 2015 et 2018, calculée par espèce sur le Tchad (≈ +2 %/an) :
facteur = (1 + g)^(année − 2018).

Mise sur grille : chaque maille WRF est sous-échantillonnée (N×N points entre ses coins, geo_em XLAT_C/XLONG_C) et reçoit
la moyenne des flux DACCIWA (kg m⁻² s⁻¹) des mailles 0,1° qui tombent dessus ; flux conservé, contrôle des totaux à la fin.

Profils horaires (heure locale = UTC+1), moyenne 1 sur 24 h — HYPOTHÈSE à documenter, faute de profils africains publiés par secteur :
  - residential (cuisine au bois et au charbon) : pics 6–8 h et 18–21 h ;
  - transport : pics 7–9 h et 17–20 h ;
  - waste (brûlage des déchets) : soirée 17–22 h ;
  - other_chm (fabrication du charbon de bois), manufacturing, energy, flaring, aviation : constants.

  emissions_dacciwa.py DOSSIER_WRF  (contient wrfinput_d01/d02 ; geo_em lus dans ../wps ou le dossier du test)
"""
import os
import sys, glob
from pathlib import Path
import numpy as np, netCDF4

DAC = Path(os.path.expanduser("~/WRF_RUNS/ndjamena_fenetres/donnees/dacciwa2/nc"))
GEO = Path(os.path.expanduser("~/WRF_RUNS/ndjamena_chem_test/wps"))
ANNEE = 2018
SECTEURS = ["residential", "transport", "waste", "other_chm", "manufacturing", "energy", "flaring", "aviation"]
SOUS = {"d01": 9, "d02": 4}            # sous-échantillonnage par maille (27 km → 9×9 ≈ 3 km ; 9 km → 4×4)

# profils horaires, heure locale 0–23 (normalisés à une moyenne de 1)
def _profil(pics, fond=0.4):
    p = np.full(24, fond)
    for (a, b, poids) in pics:
        p[a:b] += poids
    return p / p.mean()
PROFILS = {"residential": _profil([(6, 9, 2.0), (18, 22, 2.0)], 0.3),
           "transport": _profil([(7, 10, 1.5), (17, 21, 1.5)], 0.4),
           "waste": _profil([(17, 23, 2.5)], 0.3)}
CONSTANT = np.ones(24)


def lire(espece):
    f = glob.glob(str(DAC / f"*_{espece}__yearly" / f"*_{ANNEE}.nc"))[0]
    with netCDF4.Dataset(f) as d:
        la, lo = d["lat"][:].astype(float), d["lon"][:].astype(float)
        return la, lo, {s: np.squeeze(d[s][:]).filled(0.0).astype(float) for s in SECTEURS}


def croissance(espece):
    """Taux annuel moyen 2015→2018 de DACCIWA2 sur le Tchad (boîte 7,4–23,5° N, 13,4–24° E), toutes sources."""
    v = []
    for an in (2015, 2018):
        f = glob.glob(str(DAC / f"*_{espece}__yearly" / f"*_{an}.nc"))[0]
        with netCDF4.Dataset(f) as d:
            la, lo = d["lat"][:], d["lon"][:]
            x = np.squeeze(d["SumSectors"][:])
            v.append(float(x[np.ix_((la >= 7.4) & (la <= 23.5), (lo >= 13.4) & (lo <= 24))].mean()))
    return (v[1] / v[0]) ** (1 / 3) - 1


def poids_grille(geo, n, la, lo):
    """Indices (j, i) DACCIWA des n×n sous-points de chaque maille WRF."""
    with netCDF4.Dataset(geo) as g:
        latc, lonc = g["XLAT_C"][0].astype(float), g["XLONG_C"][0].astype(float)     # coins (ny+1, nx+1)
    f = (np.arange(n) + 0.5) / n
    a, b = np.meshgrid(f, f, indexing="ij")
    def interp(c):
        c00, c01, c10, c11 = c[:-1, :-1], c[:-1, 1:], c[1:, :-1], c[1:, 1:]
        return (c00[..., None, None] * (1 - a) * (1 - b) + c01[..., None, None] * (1 - a) * b
                + c10[..., None, None] * a * (1 - b) + c11[..., None, None] * a * b)
    sla, slo = interp(latc), interp(lonc)                                       # (ny, nx, n, n)
    dla, dlo = la[1] - la[0], lo[1] - lo[0]
    jj = np.clip(np.rint((sla - la[0]) / dla).astype(int), 0, len(la) - 1)
    ii = np.clip(np.rint((slo - lo[0]) / dlo).astype(int), 0, len(lo) - 1)
    return jj, ii


def sur_grille(champ, jj, ii):
    return champ[jj, ii].mean(axis=(-1, -2))


def ecrire(nom, wrfinput, champs_h, heures_utc, date):
    with netCDF4.Dataset(wrfinput) as w:
        ny, nx = w.dimensions["south_north"].size, w.dimensions["west_east"].size
        attrs = {k: w.getncattr(k) for k in ["DX", "DY", "CEN_LAT", "CEN_LON", "TRUELAT1", "TRUELAT2", "MOAD_CEN_LAT",
                                               "STAND_LON", "MAP_PROJ", "MMINLU", "NUM_LAND_CAT", "ISWATER", "ISLAKE",
                                               "ISICE", "ISURBAN", "ISOILWATER", "GRID_ID", "PARENT_ID",
                                               "I_PARENT_START", "J_PARENT_START", "PARENT_GRID_RATIO", "DT",
                                               "WEST-EAST_GRID_DIMENSION", "SOUTH-NORTH_GRID_DIMENSION",
                                               "BOTTOM-TOP_GRID_DIMENSION"] if k in w.ncattrs()}
    with netCDF4.Dataset(nom, "w", format="NETCDF3_64BIT_OFFSET") as o:
        o.createDimension("Time", None); o.createDimension("DateStrLen", 19)
        o.createDimension("west_east", nx); o.createDimension("south_north", ny); o.createDimension("emissions_zdim", 1)
        for k, v in attrs.items():
            o.setncattr(k, v)
        o.TITLE = f"EMISSIONS humaines DACCIWA2 2018 prolonge a {date[:4]} (+croissance 2015-2018) (ECCAD, Keita et al. 2021) pour WRF-Chem GOCART, emiss_opt=6"
        t = o.createVariable("Times", "S1", ("Time", "DateStrLen"))
        for k, h in enumerate(heures_utc):
            t[k] = np.array(list(f"{date}_{h:02d}:00:00"), dtype="S1")
        for var, (unite, cube) in champs_h.items():
            v = o.createVariable(var, "f4", ("Time", "emissions_zdim", "south_north", "west_east"))
            v.FieldType = 104; v.MemoryOrder = "XYZ"; v.description = var; v.units = unite; v.stagger = ""
            v[:] = cube[:, None, :, :]


def main():
    run = Path(sys.argv[1])
    especes = {e: lire(e) for e in ["bc", "oc", "so2"]}
    la, lo = especes["bc"][0], especes["bc"][1]
    bilan = []
    for dom in ["d01", "d02"]:
        wi = run / f"wrfinput_{dom}"
        if not wi.exists():
            continue
        with netCDF4.Dataset(wi) as w:
            date = "".join(w["Times"][0].astype(str))[:10]
            xla, xlo = w["XLAT"][0], w["XLONG"][0]
        jj, ii = poids_grille(GEO / f"geo_em.{dom}.nc", SOUS[dom], la, lo)
        # flux horaire (24, ny, nx) par espèce, kg m⁻² s⁻¹
        h_utc = np.arange(24); h_loc = (h_utc + 1) % 24
        an_cible = int(date[:4])
        cubes = {}
        for e, (_, _, sect) in especes.items():
            tot = 0
            for s in SECTEURS:
                g = sur_grille(sect[s], jj, ii)
                prof = PROFILS.get(s, CONSTANT)[h_loc]
                tot = tot + prof[:, None, None] * g[None]
            g_an = croissance(e); fac = (1 + g_an) ** (an_cible - ANNEE)
            tot = tot * fac
            bilan.append(f"{dom} {e.upper():3s} croissance DACCIWA2 2015–2018 {100 * g_an:+.2f} %/an → facteur {fac:.3f} pour {an_cible}")
            cubes[e] = tot
            # contrôle : moyenne journalière sur grille WRF face à la moyenne DACCIWA sur la même zone
            m = (la >= xla.min()) & (la <= xla.max()); n = (lo >= xlo.min()) & (lo <= xlo.max())
            ref = sum(sect[s] for s in SECTEURS)[np.ix_(m, n)].mean()
            bilan.append(f"{dom} {e.upper():3s} flux moyen WRF {tot.mean():.3e} / DACCIWA même zone {ref:.3e} kg m⁻² s⁻¹ (rapport {tot.mean() / ref / fac:.3f}, hors facteur d'année)")
        champs = {"E_BC": ("ug m^-2 s^-1", cubes["bc"] * 1e9), "E_OC": ("ug m^-2 s^-1", cubes["oc"] * 1e9),
                  "E_PM_25": ("ug m^-2 s^-1", np.zeros_like(cubes["bc"])), "E_PM_10": ("ug m^-2 s^-1", np.zeros_like(cubes["bc"])),
                  "E_SO2": ("mol km^-2 hr^-1", cubes["so2"] * 1e6 * 3600 / 0.064), "E_SULF": ("mol km^-2 hr^-1", np.zeros_like(cubes["bc"]))}
        for demi, sl in [("00z", slice(0, 12)), ("12z", slice(12, 24))]:
            ecrire(run / f"wrfchemi_{demi}_{dom}", wi, {k: (u, c[sl]) for k, (u, c) in champs.items()}, h_utc[sl], date)
        j, i = np.unravel_index(((xla - 12.1348) ** 2 + (xlo - 15.0557) ** 2).argmin(), xla.shape)
        bilan.append(f"{dom} N'Djamena E_BC moyen {champs['E_BC'][1][:, j, i].mean():.4f} µg m⁻² s⁻¹, "
                     f"E_OC {champs['E_OC'][1][:, j, i].mean():.4f}, E_SO2 {champs['E_SO2'][1][:, j, i].mean():.3f} mol km⁻² h⁻¹ ; "
                     f"E_BC heure par heure (UTC) : {np.round(champs['E_BC'][1][:, j, i], 3).tolist()}")
    print("\n".join(bilan))


if __name__ == "__main__":
    main()
