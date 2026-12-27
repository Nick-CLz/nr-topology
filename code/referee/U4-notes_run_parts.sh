#!/bin/sh
# sequential run of all parts of check_proof.py; logs only into the folder U4/logs
CP=code/check_proof.py
LD=code/referee/U4-notes_logs
run() { name="$1"; shift; s=$(date +%s); python3 -I "$CP" "$@" > "$LD/$name.log" 2>&1; echo "exit $?" >> "$LD/$name.log"; e=$(date +%s); echo "$name $((e-s)) s: $(tail -1 $LD/$name.log)" >> "$LD/summary.txt"; }
: > "$LD/summary.txt"
for p in squares elementary newton degrees monotone kernel second topology negative shifttopology shiftkernel limits refined short shiftproducts shiftkappa; do run $p $p; done
run large_607 large 607; run large_1500 large 1500; run large_4000 large 4000; run large_9000 large 9000; run negative_2500 negative 2500
echo done >> "$LD/summary.txt"
