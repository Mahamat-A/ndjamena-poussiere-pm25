"""Correction de l'humidité du sol initiale (SMOIS, SH2O) dans wrfinput_d0N — 08/12/2026.
Constat (vérifié sur F1 et F3, d01 et d02) : l'interpolation ERA5 → metgrid/real laisse des couches ≤ 0 (min −0,006) ;
TOUTES les mailles qui en ont sautent à 0,2–0,4 dès la 1re sortie sans pluie (Noah), AUCUNE autre ; 1 à 12 % du désert n'émet plus.
Correction minimale : dans les seules mailles touchées, chaque couche ≤ 0 prend la plus petite valeur positive de la même maille
(profil gardé sec, aucune donnée inventée). SH2O reçoit la même valeur (pas de sol gelé ici). Rien d'autre n'est modifié.
  corriger_smois.py FICHIER_wrfinput [...]   (modifie le fichier sur place ; écrit un résumé)
"""
import sys
import numpy as np, netCDF4


def corriger(chemin):
    with netCDF4.Dataset(chemin, "r+") as d:
        sm = np.asarray(d["SMOIS"][0]); terre = np.asarray(d["XLAND"][0]) < 1.5
        bad = (sm <= 0) & terre[None]
        mailles = bad.any(0)
        pos = np.where(sm > 0, sm, np.inf).min(0)
        pos = np.where(np.isfinite(pos), pos, 0.005)                 # maille sans aucune couche positive : 0,005 (≈ air sec ERA5)
        new = np.where(bad, pos[None], sm)
        d["SMOIS"][0] = new
        if "SH2O" in d.variables:
            sh = np.asarray(d["SH2O"][0]); d["SH2O"][0] = np.where(bad, pos[None], sh)
        reste = int(((new <= 0) & terre[None]).sum())
    return int(mailles.sum()), int(bad.sum()), reste


if __name__ == "__main__":
    for f in sys.argv[1:]:
        m, c, r = corriger(f)
        print(f"{f} : {m} mailles corrigées ({c} couches ≤ 0) ; couches ≤ 0 restantes sur terre : {r}")
