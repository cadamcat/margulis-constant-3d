#!/bin/bash
# usage: finish.sh [LOGDIR]   (default: logs, the logs of the run reported in the paper).  Completeness of every region, then the endgame.
# LOGDIR/*.log are main logs, LOGDIR/redo/*.log replace the main log of single tasks.
cd "$(dirname "$0")" || exit 1; D=${1:-logs}; PY=${PYTHON:-python3}; bad=0; shopt -s nullglob
for R in A1 A2 A3 A4 A5 B1 B2 B3; do "$PY" collect.py $R $R.fr "$D"/$R.*.log "$D"/redo/$R.*.log || bad=1; done
"$PY" endgame.py regions.txt "$D"/*.log "$D"/redo/*.log || bad=1; exit $bad
