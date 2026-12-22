#!/bin/bash
# Gardien de mémoire pour wrf.exe : (1) rend les wrf.exe prioritaires pour le « tueur » de Linux (oom_score_adj = 1000),
# afin qu'un manque de mémoire tue WRF et non les autres programmes ; (2) arrête proprement WRF si la mémoire disponible
# passe sous SEUIL_KO. Journal : gardien.log. S'arrête tout seul quand WRF est fini.
SEUIL_KO=1000000
MPIRUN=$1
echo "$(date '+%F %T') gardien démarré, mpirun=$MPIRUN, seuil $((SEUIL_KO/1000)) Mo" >> gardien.log
while kill -0 "$MPIRUN" 2>/dev/null; do
    for p in $(pgrep -x wrf.exe); do
        [ "$(cat /proc/$p/oom_score_adj 2>/dev/null)" != "1000" ] && echo 1000 > /proc/$p/oom_score_adj 2>/dev/null
    done
    dispo=$(awk '/MemAvailable/ {print $2}' /proc/meminfo)
    if [ "$dispo" -lt "$SEUIL_KO" ]; then
        echo "$(date '+%F %T') ARRÊT : mémoire disponible $((dispo/1000)) Mo < seuil" >> gardien.log
        kill "$MPIRUN"; sleep 10; kill -9 "$MPIRUN" 2>/dev/null
        break
    fi
    sleep 5
done
echo "$(date '+%F %T') gardien terminé" >> gardien.log
