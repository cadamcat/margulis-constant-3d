#!/bin/bash
# Controls of the verifier: enclosures against Arb at 200 bits, soundness fuzz at 135 numerically computed triples of 130 closed census manifolds (918 parameter vectors, pts2.txt),
# sabotaged searches, and a pointwise re-evaluation of certificate records that uses no verifier code.  About ten minutes.  usage: controls.sh
cd "$(dirname "$0")" || exit 1; PY=${PYTHON:-python3}; W=$(mktemp -d "${TMPDIR:-/tmp}/controls.XXXXXX")
sed '/^int main(int argc/,$d' ../verify2.cpp > "$W/vlib2.cpp"
sed 's/^\[\[noreturn\]\] static void die.*/struct Dead{ string m; }; [[noreturn]] static void die(const char*m){ throw Dead{m}; }/' "$W/vlib2.cpp" > "$W/vthrow2.cpp"
c++ -O2 -ffp-contract=off -std=c++17 -w -I"$W" -o "$W/vtest2" vtest2.cpp && c++ -O2 -ffp-contract=off -std=c++17 -w -I"$W" -o "$W/vfuzz2" vfuzz2.cpp || exit 1
echo "== enclosures against Arb"; "$W/vtest2" 7 15000 | "$PY" vtest2.py
echo "== fuzz at genuine minimal triples"; "$W/vfuzz2" 3 4000 < pts2.txt; grep "m003(-3,1)" pts2.txt | "$W/vfuzz2" 5 60000 FFGGFFgFg FFGGfGfGG
echo "== sabotaged searches"; "$PY" sabotage.py "$W"
echo "== pointwise re-evaluation of certificate records; second line: control with one row dropped, violations expected"
"$W/good" mode=tasks ch=2 c=0.775 th0=0.8 B=0 ft=0 gt=0 gs=1 cert=1 boxes=../A1.fr P=2000 r=3 budget=200000 kt=0.2 adopt=0.92 d5=42 ddeep=54 rec=200 rw=3 thin=0.25 > "$W/a.cert" 2>/dev/null
"$PY" sample_check.py "$W/a.cert" 2000; "$PY" sample_check.py "$W/a.cert" 2000 sabotage
