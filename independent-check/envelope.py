#!/usr/bin/env python3
"""Verify the binary64 ends of the eight independent reduction envelopes."""
import argparse
import subprocess
from flint import arb, ctx

ctx.prec = 200
c = arb("0.775")
c0 = arb("0.104")
theta = arb("0.8")
p = arb.pi() / 2
r = ((c / 2).sinh() / (theta / 2).sin()).asinh()
a = (theta / 2).cos()
b = (c / 2).cosh()
d = (c / 2).sinh() * (theta / 2).sin()
e = (c0 / 2).sinh().log()
f = arb("0.03").log()

parser = argparse.ArgumentParser()
parser.add_argument("checker")
args = parser.parse_args()
for name in "A1 A2 A3 A4 A5 B1 B2 B3".split():
    ft = name in ("A3", "A4", "A5")
    gt = name in ("A5", "B3")
    case_b = name.startswith("B")
    neg = name in ("A2", "A4", "B2")
    angle_g = (-p, -theta / 2) if neg else (theta / 2, p)
    fbase = (a, b) if ft else (c0 / 4, c / 4) if case_b else (0, c / 2)
    fim = (0, d) if ft else (0, p / 2) if case_b else (theta / 2, p)
    exact = [
        fbase, fim, (a, b) if gt else (0, c / 2),
        (-d, d) if gt else angle_g,
        ((f if case_b else e), c / 2) if gt else (0, r),
        (-p, p), (0, 0) if case_b else (e, c / 2) if ft else (0, r),
    ]
    ends = subprocess.check_output([args.checker, "envelope", name], text=True).split()
    if len(ends) != 14:
        raise ValueError(f"{name} has {len(ends)} endpoints")
    for j, (lo, hi) in enumerate(exact):
        L, H = [arb(float.fromhex(x)) for x in ends[2*j:2*j+2]]
        if not (L <= arb(lo) and H >= arb(hi)):
            raise ValueError(f"{name} coordinate {j}: [{L}, {H}] vs. {lo}, {hi}")
    print(f"{name} encloses every analytic endpoint")
