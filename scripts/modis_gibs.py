"""AOD MODIS Deep Blue (Terra ~09:30 UTC, Aqua ~12:30 UTC au-dessus du Tchad) depuis les images NASA GIBS (sans compte).
Les PNG de GIBS sont sans perte : chaque couleur correspond exactement à une classe de l'échelle MODIS_VIIRS_AOD
(150 classes de 0,005 à 0,4 de large) ; on prend le milieu de la classe. Cadre : 3–25° N, 3–29° E, pixel 0,05°."""
import os
import re, numpy as np
from pathlib import Path
from PIL import Image
DOS = Path(os.path.expanduser("~/WRF_RUNS/ndjamena_fenetres/donnees/modis"))
def table():
    t = {}
    for rgb, val in re.findall(r'rgb="(\d+,\d+,\d+)" transparent="false"[^>\n]*? value="\[([^\])"]+)[\])]"', (DOS / "MODIS_VIIRS_AOD.xml").read_text()):
        b = [float(x) for x in val.split(",")]
        # classe [-1, 0) (« < 0 ») : petites valeurs négatives du produit (bruit autour de 0), PAS −0,5 → décodée 0
        # (correction du 05/12/2026 : l'ancien décodage donnait −0,5 et faisait baisser les moyennes au sud de 11,5 N)
        t[tuple(int(c) for c in rgb.split(","))] = 0.0 if (len(b) == 2 and b[1] == 0) else (np.mean(b) if len(b) == 2 else b[0])
    return t
def lire(png, t=None):
    t = t or table()
    im = np.asarray(Image.open(png).convert("RGBA"))
    a = np.full(im.shape[:2], np.nan)
    opaque = im[..., 3] > 0
    for rgb, v in t.items():
        a[opaque & np.all(im[..., :3] == rgb, axis=-1)] = v
    n_op, n_ok = opaque.sum(), np.isfinite(a).sum()
    lat = 25 - (np.arange(im.shape[0]) + 0.5) * 22 / im.shape[0]
    lon = 3 + (np.arange(im.shape[1]) + 0.5) * 26 / im.shape[1]
    return a, lat, lon, n_op, n_ok
if __name__ == "__main__":
    t = table(); print(len(t), "couleurs")
    for f in sorted(DOS.glob("*_DB_*.png")):
        a, la, lo, n_op, n_ok = lire(f, t)
        j, i = np.abs(la - 12.13).argmin(), np.abs(lo - 15.06).argmin()
        bloc = a[j - 2:j + 3, i - 2:i + 3]
        print(f.name, f"pixels avec donnée {n_op}, décodés {n_ok} ; N'Djamena (±0,1°) : {np.nanmean(bloc):.2f} ({np.isfinite(bloc).sum()} px) ; médiane cadre {np.nanmedian(a):.2f}")


def telecharger(jour, sat):
    """Image GIBS Deep Blue du jour (AAAA-MM-JJ) pour Terra ou Aqua ; ne retélécharge pas. Renvoie le chemin ou None."""
    import subprocess
    f = DOS / f"{sat}_DB_{jour}.png"
    if not f.exists() or f.stat().st_size < 1000:
        url = ("https://gibs.earthdata.nasa.gov/wms/epsg4326/best/wms.cgi?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0"
               f"&LAYERS=MODIS_{sat}_AOD_Deep_Blue_Combined&CRS=EPSG:4326&BBOX=3,3,25,29&WIDTH=520&HEIGHT=440"
               f"&FORMAT=image/png&TRANSPARENT=TRUE&TIME={jour}")
        subprocess.run(["curl", "-s", "-m", "120", url, "-o", str(f)])
    try:
        from PIL import Image
        Image.open(f).verify(); return f
    except Exception:
        f.unlink(missing_ok=True); return None
