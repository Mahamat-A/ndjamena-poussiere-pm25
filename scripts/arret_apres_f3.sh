#!/bin/bash
# Arrête l'enchaînement v2 dès que la fenêtre 3 (2021-22_propre) est terminée (batterie comprise), avant que la fenêtre 4 lance WRF.
# Décision de l'auteur le 07/12/2026 : corriger l'émission avant de relancer. Arrêt par PID vérifié, pas de pkill -f.
J=~/WRF_RUNS/ndjamena_fenetres/runs_v2/journal.log; P=3524797
while ! grep -q "2021-22_propre terminé" "$J"; do
  kill -0 $P 2>/dev/null || { echo "$(date '+%F %T') gardien : enchaînement déjà terminé, rien à faire" >> "$J"; exit 0; }
  sleep 15
done
if grep -q "enchainer_v2.py" /proc/$P/cmdline 2>/dev/null; then
  desc() { for c in $(pgrep -P "$1"); do desc "$c"; echo "$c"; done; }
  E=$(desc $P)
  kill -TERM $P $E 2>/dev/null; sleep 10; kill -KILL $P $E 2>/dev/null
  echo "$(date '+%F %T') ARRÊT VOULU après 2021-22_propre (décision du 07/12 : corriger l'émission du Djourab avant de relancer). PID $P et descendants : ${E//$'\n'/ }" >> "$J"
fi
