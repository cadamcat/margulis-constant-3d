#!/bin/bash
# usage: run.sh P "r1 r2 ..." [REGION...]
# Certified search of the task classes r mod P of each region: csearch writes certificates to a pipe, verify2 checks them and writes logs/new/REGION.P.r.log.
# One pipeline per class, regions in order; resumable (tasks with an OK line are not repeated).
# A task on which the verifier rejects the search repeatedly gets a line "SKIP id" (collect.py then reports it as missing; use redo.sh).
cd "$(dirname "$0")" || exit 1
P=$1; RS=$2; shift 2; C=0.775; TH=0.8; T=$(mktemp -d "${TMPDIR:-/tmp}/margulis.XXXXXX"); O=${LOGDIR:-logs/new}; mkdir -p "$O"
CX=$(command -v g++ || command -v c++)
$CX -O3 -march=native -fno-math-errno -fno-trapping-math -ffp-contract=fast -std=c++17 -w -o "$T/cs" csearch.cpp || exit 9
$CX -O3 -march=native -ffp-contract=off -std=c++17 -w -o "$T/vf" verify2.cpp || exit 9
set -o pipefail
REG=("$@"); [ ${#REG[@]} -eq 0 ] && REG=(B1 B2 B3 A3 A4 A5 A2 A1)
AL=(0.3 0.35 0.4 0.25 0.2 0.45)
one(){ r=$1; for n in "${REG[@]}"; do ch=$(awk -v n=$n '$1==n{$1="";print}' regions.txt); L=$O/$n.$P.$r; [ -f $L.done ] && continue; k=0; last=-1
  while true; do
    "$T/cs" mode=tasks ch=2 c=$C th0=$TH $ch cert=1 boxes=$n.fr P=$P r=$r budget=20000000 log=$L.log kt=0.2 adopt=0.92 d5=42 ddeep=54 rec=200 rw=3 thin=0.25 alpha=${AL[$k]} 2>>$L.err | "$T/vf" mode=tasks c=$C c0=0.104 th0=$TH $ch boxes=$n.fr log=$L.log >>$L.verr 2>&1 && { touch $L.done; echo "$n class $r mod $P finished"; break; }
    id=$("$T/cs" mode=next ch=2 c=$C th0=$TH $ch boxes=$n.fr P=$P r=$r log=$L.log 2>/dev/null); echo "$n class $r alpha ${AL[$k]}: pipeline stopped at task $id, retry" >>$L.verr
    if [ "$id" = "$last" ]; then k=$((k+1)); else k=1; last=$id; fi
    [ -z "$id" ] && { echo "$n class $r mod $P: no next task, stop"; break; }
    [ $k -ge 6 ] && { echo "SKIP $id" >>$L.log; echo "$n class $r: task $id skipped"; k=0; last=-1; }
  done; done; }
for r in $RS; do one $r & done; wait
