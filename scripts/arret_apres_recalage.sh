#!/bin/bash
# Arrête la chaîne v3 dès que F2 et le recalage sont finis, avant que F1 lance WPS/WRF.
# Décision de l'auteur le 09/12/2026 : ne plus lancer de calcul, passer à l'écriture. Arrêt par PID vérifié, pas de pkill -f.
J=~/WRF_RUNS/ndjamena_fenetres/runs_v3/journal.log; P=4580
while ! grep -q "recalage :" "$J"; do
  kill -0 $P 2>/dev/null || { echo "$(date '+%F %T') gardien : chaîne déjà terminée, rien à faire" >> "$J"; exit 0; }
  sleep 10
done
if grep -q "enchainer_v3.py" /proc/$P/cmdline 2>/dev/null; then
  desc() { for c in $(pgrep -P "$1"); do desc "$c"; echo "$c"; done; }
  E=$(desc $P)
  kill -TERM $P $E 2>/dev/null; sleep 10; kill -KILL $P $E 2>/dev/null
  echo "$(date '+%F %T') ARRÊT VOULU après F2 et le recalage (décision du 09/12 : plus de nouveaux calculs, passer à l'écriture). PID $P et descendants : ${E//$'\n'/ }" >> "$J"
fi
