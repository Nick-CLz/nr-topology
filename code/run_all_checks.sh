#!/bin/sh
# Runs every part of check_proof.py, at most seven at a time (about two minutes), one log file per part.
#   sh code/run_all_checks.sh [log folder]        default: logs/check_proof
# The last line of every log is "exit 0" if all checks of the part passed.
HERE=$(cd "$(dirname "$0")" && pwd); CP="$HERE/check_proof.py"; LD="${1:-$HERE/../logs/check_proof}"; mkdir -p "$LD"
run() { name="$1"; shift; python3 "$CP" "$@" > "$LD/$name.log" 2>&1; echo "exit $?" >> "$LD/$name.log"; }
( run squares squares; run elementary elementary; run newton newton; run degrees degrees ) &
( run monotone monotone; run kernel kernel; run second second ) &
( run topology topology; run negative negative; run shifttopology shifttopology; run shiftkernel shiftkernel ) &
( run shifts shifts; run limits limits; run refined refined ) &
( run large_607 large 607; run large_1500 large 1500; run shiftexact shiftexact; run shiftproducts shiftproducts ) &
( run large_4000 large 4000; run shiftode shiftode ) &
( run large_9000 large 9000; run negative_2500 negative 2500 ) &
wait
bad=0
for f in "$LD"/*.log; do e=$(tail -1 "$f"); echo "$(basename "$f" .log): $e"; [ "$e" = "exit 0" ] || bad=1; done
[ $bad = 0 ] && echo "all parts passed" || { echo "SOME PARTS FAILED"; exit 1; }
