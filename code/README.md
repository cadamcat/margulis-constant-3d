# The Margulis constant for orientable hyperbolic 3-manifolds: programs and data

Companion to the paper by Yao Xu, https://doi.org/10.5281/zenodo.25825506. Licence: MIT.

## Requirements
- A C++17 compiler (`c++`) on a machine with IEEE double precision arithmetic, `bash`, `awk`.
- Python 3 with `python-flint` (0.9.0 used) for ball arithmetic, and `snappy` (3.3.2 used) for `weeks_group.py` only: `pip install python-flint snappy`.
  Set `PYTHON=/path/to/python` if `python3` is not the right interpreter.

`verify2.cpp` must be compiled without `-ffast-math` and with `-ffp-contract=off`; the scripts do this.

## Verification
| Step | Command | Time | Expected result |
|---|---|---|---|
| 1. Upper trees | `./check_top.sh` | seconds | `frontier identical` for the 8 regions; the control is rejected |
| 2. Tasks (Proposition 4.1) | see below | about 15 to 20 CPU hours | one `OK` line for each of the 254,512 tasks |
| 3. Completeness, relators, at most one solution | `./finish.sh` (archived logs) or `./finish.sh logs/new` | seconds | `COMPLETE` 8 times, `survivor boxes 8 ALL CLUSTERS RESOLVED` |
| 4. Exact solution, closed form, value | `python3 exact_weeks.py`, `python3 value.py` | seconds | `OK`; 0.7744266070099841965525... |
| 5. Weeks group: generation, value below 0.775 | `python3 weeks_group.py` | seconds | `OK` |
| 6. Gieseking manifold (orientability remark) | `python3 gieseking.py` | seconds | `cosh d = 5/4` twice |
| 7. Tests of the verifier, including failing controls | `controls/controls.sh` | about 5 minutes | 0 violations; the sabotaged searches fail at the Weeks box |

### Step 2
The certificates are not archived; they are produced and checked in one pipe. The tasks are divided into P classes. With P = 16, on 8 cores:

    ./run.sh 16 "0 1 2 3 4 5 6 7"
    ./run.sh 16 "8 9 10 11 12 13 14 15"
    for t in 744 1888 28433 31971; do ./redo.sh A1 $t; done
    ./redo.sh B1 24755
    ./finish.sh logs/new

`run.sh` is resumable: tasks that already have an `OK` line in `logs/new` are skipped. For a quick sample use a large P, for example
`LOGDIR=logs/sample ./run.sh 1000 "3"` (259 tasks, under a minute).
In the five tasks repeated by `redo.sh`, `csearch.cpp` leaves boxes after trying only short words; `csearch_redo.cpp` (one changed line) tries longer words.
Trees can differ slightly between compilers and processors, because the search is not required to be reproducible. If another task keeps a box or is
reported as missing, repeat it with `redo.sh REGION TASK`. Every accepted tree is a complete proof for its task.

## Files
- `verify2.cpp`: the verifier. `CERT2.md`: certificate format and the conditions that are checked.
- `csearch.cpp`, `csearch_redo.cpp`: the search. Nothing depends on its correctness.
- `regions.txt`: options of the eight regions. `REGION.top.cert`: upper trees. `REGION.fr`: tasks (boxes in hexadecimal floating point).
- `logs/`: output of the verifier for the run reported in the paper (`REGION.16.CLASS.log`), and `logs/redo/` for the five repeated tasks.
- `collect.py`, `endgame.py`: called by `finish.sh`.
- `controls/`: tests. `pts2.txt`: numerically computed triples of closed census manifolds.
- `SHA256SUMS`: checksums (`shasum -a 256 -c SHA256SUMS`).
