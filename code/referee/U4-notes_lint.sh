#!/bin/sh
# lint.sh FILE...: check single files of the project against the compiled modules (prints all messages); writes only into my folder
cd lean
O=scratch/ref/final/U4/lint
for m in "$@"; do
  s=$(date +%s); CHK_TIME=240 sh scratch/chk_final.sh NRConjecture/$m.lean > $O/$m.log 2>&1; e=$?; t=$(( $(date +%s) - s ))
  echo "$m exit $e, $t s, $(wc -l < $O/$m.log | tr -d ' ') lines of messages" >> $O/summary.txt
done
