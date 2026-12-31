# Independent interval check

This checker provides an independent interval exclusion for the normalized minimal triples in the paper's computation section. Its source is separate from the author's interval verifier. It checks the interval enclosures and every proposed tree split; proposed cuts and words only guide the search. When a proposed cut shrinks a box, the slab that the cut removes is checked separately as a box of its own, and a box that cannot be closed is retained as a gap.

The lower-check evidence uses the author's frontier files in `../code/` as starting boxes. They are hints only: each exclusion must be verified by the independent interval checker. The short upper-tree replay below uses the included A1 tree input.

## Requirements and build

Use a C++17 compiler and Python 3 with `python-flint` 0.9 or later. The checker requires IEEE binary64 round-to-nearest. Do not enable fast math or fused multiply-add contraction.

From this directory:

```sh
c++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -o boxcheck boxcheck.cpp
python3 envelope.py ./boxcheck
./boxcheck top A1 A1.replayed 20 < data/A1.top.cert
```

The build takes a few seconds. The envelope check prints one success line for each of the eight regions and takes a few seconds. The A1 replay takes about one second on a recent processor; it reports the tree depth, interval checks, and zero gaps. The output frontier is written to `A1.replayed`.

Build the included reference checker, a second box checker written separately in long-double interval arithmetic, and run the failing-control checks:

```sh
c++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -o reference-checker reference_checker.cpp
python3 controls.py ./boxcheck ./reference-checker
```

The control script prints successful reference-control checks and reports each deliberately damaged input as rejected. It takes several seconds. The final control log is archived at `out/final-controls.log`.

## Archived summary evidence

- `out/final-upper/envelope.log` records the independent envelope checks.
- `out/final-upper/replay.log` records the verified upper-tree statistics for all eight regions.
- `out/final-coverage-audit.log`, `out/primary-summary.jsonl`, and `out/repair-metrics.jsonl` record the lower-frontier coverage audit and repair summaries.
- `out/final-controls.log` records the deliberately failing control cases.
