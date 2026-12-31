#!/bin/bash
# The eight top trees: the root box contains the whole region (function rootcheck of verify2.cpp), the tree is valid, and its open leaves are exactly the tasks in REGION.fr.
cd "$(dirname "$0")" || exit 1; mkdir -p build; bad=0
c++ -O3 -march=native -ffp-contract=off -std=c++17 -w -o build/vf verify2.cpp || exit 9
for R in A1 A2 A3 A4 A5 B1 B2 B3; do OPT=$(awk -v n=$R '$1==n{$1="";print}' regions.txt)
  build/vf mode=top c=0.775 c0=0.104 th0=0.8 $OPT out=build/$R.fr < $R.top.cert || bad=1
  if cmp -s build/$R.fr $R.fr; then echo "$R frontier identical ($(wc -l < $R.fr) tasks)"; else echo "$R FRONTIER DIFFERS"; bad=1; fi; rm -f build/$R.fr; done
# control: a top tree checked against the wrong region must be rejected
if build/vf mode=top c=0.775 c0=0.104 th0=0.8 $(awk '$1=="A2"{$1="";print}' regions.txt) out=build/x.fr < A1.top.cert >/dev/null 2>&1; then echo "CONTROL FAILED"; bad=1; else echo "control (A1 tree offered as region A2): rejected"; fi; rm -f build/x.fr
exit $bad
