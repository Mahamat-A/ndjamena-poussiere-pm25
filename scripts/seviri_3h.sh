#!/bin/bash
# SEVIRI Dust RGB (EUMETView WMS, sans compte), toutes les heures, cadre 3–25° N, 3–29° E, 780×660 (comme le test du 01/12).
#   seviri_horaire.sh AAAA-MM-JJ AAAA-MM-JJ   (début inclus, fin exclue)  ->  ../donnees/seviri/dust_AAAA-MM-JJ_HH.png
D=$HOME/WRF_RUNS/ndjamena_fenetres/donnees/seviri
d=$1
while [ "$d" != "$2" ]; do
  for h in ${HEURES:-$(seq -w 0 23)}; do
    f=$D/dust_${d}_${h}.png
    [ -s "$f" ] && file "$f" | grep -q PNG && continue
    for essai in 1 2 3; do
      curl -s -m 90 "https://view.eumetsat.int/geoserver/ows?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=msg_fes:rgb_dust&STYLES=&CRS=EPSG:4326&BBOX=3,3,25,29&WIDTH=780&HEIGHT=660&FORMAT=image/png&TIME=${d}T${h}:00:00Z" -o "$f"
      file "$f" | grep -q PNG && break; rm -f "$f"; sleep 10
    done
  done
  d=$(date -I -d "$d + 1 day")
done
echo "fini $1 → $2 : $(ls $D/dust_*.png | wc -l) images au total"
