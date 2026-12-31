#!/bin/bash
# usage: redo.sh REGION TASK [CUTOFF] [OUTDIR] : one task with csearch_redo.cpp, checked by the same verifier; log OUTDIR/REGION.TASK.cCUTOFF.log
# csearch_redo.cpp differs from csearch.cpp in one line: it looks for longer words before it gives up on a tiny box.
cd "$(dirname "$0")" || exit 1; R=$1; t=$2; c=${3:-0.775}; D=${4:-logs/new/redo}; mkdir -p "$D" build; OPT=$(awk -v n=$R '$1==n{$1="";print}' regions.txt); L=$D/$R.$t.c$c.log; rm -f "$L"
[ -x build/csr ] || c++ -O3 -march=native -fno-math-errno -fno-trapping-math -ffp-contract=fast -std=c++17 -w -o build/csr csearch_redo.cpp || exit 9
[ -x build/vf ] || c++ -O3 -march=native -ffp-contract=off -std=c++17 -w -o build/vf verify2.cpp || exit 9
build/csr mode=tasks ch=2 th0=0.8 $OPT c=$c cert=1 boxes=$R.fr only=$t budget=200000000 kt=0.2 adopt=0.92 d5=42 ddeep=54 rec=200 rw=3 thin=0.25 2>/dev/null | build/vf mode=tasks c=$c c0=0.104 th0=0.8 $OPT boxes=$R.fr log="$L" 2>/dev/null
echo "$R $t c=$c: $(grep OK "$L" || tail -1 "$L")"
