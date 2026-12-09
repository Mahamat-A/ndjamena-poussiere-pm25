#!/bin/bash
# Récupère la ligne N'Djamena (148CHD010001, PM2.5) de chaque fichier horaire AirNow listé dans heures_manquantes.txt
B="https://s3-us-west-1.amazonaws.com/files.airnowtech.org/airnow"
xargs -P 12 -I{} sh -c 'l=$(curl -4 -s -m 60 --retry 2 "'"$B"'/{}" | grep "148CHD010001|N'"'"'Djamena|.*PM2.5"); echo "{}|${l:-ABSENT}"' < heures_manquantes.txt > airnow_recup.txt
echo FIN
