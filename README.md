# The Margulis constant for orientable hyperbolic 3-manifolds

This archive accompanies the paper of the same title by Yao Xu. It contains the paper, its author's programs and data, and an independent interval checker.

Developed with AI assistance; every computational step is checked in outward-rounded interval, ball or exact arithmetic and can be replayed from this archive.

## Abstract

The paper proves that the Margulis constant for orientable hyperbolic 3-manifolds is the optimal Margulis number of the Weeks manifold, approximately 0.774426607009984. It also proves that the Weeks manifold is the only orientable finite-volume hyperbolic 3-manifold with optimal Margulis number below 0.775, and gives a closed form for the constant. The proof reduces the problem to a compact family of configurations and excludes that family with interval arithmetic, leaving only the configuration realized by the Weeks manifold.

## What the archive verifies

The author's verifier checks the eight upper trees, the task certificates, the endpoint arguments, and the tests described in the paper. The independent checker supplies a separate interval exclusion for the normalized minimal triples in the computation section. It verifies the proposed partitions and inequalities with outward enclosures and retains unresolved boxes as gaps; the final archived checks report no gaps in the upper regions and complete coverage of the lower frontiers.

## Replay

Start with the command tables and requirements in [code/README.md](code/README.md). The short author checks are:

```sh
cd code
./check_top.sh
./controls/controls.sh
```

The independent check has its own [replay guide](independent-check/README.md). It documents the C++ build flags, Arb envelope check, one-region upper-tree replay, and failing controls. Its summary evidence is in `independent-check/out/`.

The author frontier files in `code/` are inputs to the independent lower replay and serve as hints for where to begin checking. They do not replace the independent interval checks.

## Citation

Yao Xu, “The Margulis constant for orientable hyperbolic 3-manifolds,” version 1.0.0. DOI: [10.5281/zenodo.25825506](https://doi.org/10.5281/zenodo.25825506).

Please cite the paper and archive when using these programs or results.
