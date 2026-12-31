#!/usr/bin/env python3
"""Exercise the checker and reject four modified proof inputs in disposable copies."""
import math
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
checker = Path(sys.argv[1]).resolve()
reference = Path(sys.argv[2]).resolve()
base = here / "data"

def header():
    return b"M\x00" + struct.pack("<dd", 0.775, 0.104) + b"V\x00\x00\x01" + struct.pack("<d", 0.8)

def root_record(box):
    return b"T\x00" + struct.pack("<14d", *box)

def pointbox(x, radius=1e-8):
    return tuple(endpoint for t in x for endpoint in (t - radius, t + radius))

def task(directory, executable, box, records, endgame=None):
    seed = directory / "seeds"
    seeds = "BOX 0 " + " ".join(float(t).hex() for t in box) + "\n"
    seed.write_text(seeds)
    args = [str(executable), "lower", "A1", str(directory / "evidence"), "0",
            str(seed), str(directory / "checkpoint")]
    if endgame is not None:
        args.append(str(endgame))
    result = subprocess.run(args, input=header() + root_record(box) + records + b"ZQ",
                            cwd=directory, capture_output=True, check=False)
    checkpoint = directory / "checkpoint"
    return result, checkpoint.read_text() if checkpoint.exists() else ""

def require_clean(result):
    run, ck = result
    assert run.returncode == 0 and ck.startswith("OK 0 "), (run.stderr, ck)

def report(name, result, detail):
    print(name, "failing control rejected.", detail)
    run, records = result
    print("  rc", run.returncode, "checkpoint", records.strip(), "stderr", run.stderr.decode().strip())

for option in ("control-weeks", "control-d0"):
    run = subprocess.run([str(reference), option], capture_output=True, check=True, text=True)
    print(option, run.stdout.strip())

with tempfile.TemporaryDirectory(prefix="controls.", dir=here) as tmp:
    dirs = {key: Path(tmp) / key for key in ("threshold-ok", "threshold-high", "word-ok", "word-deleted",
                                             "shifted-envelope", "endgame-ok", "endgame-dropped",
                                             "endgame-duplicate")}
    for d in dirs.values():
        d.mkdir()

    # Find a prescribed angle-chart displacement in (0.7745, 0.775).
    # The proof then independently verifies strict D0 on the entire box.
    x, y = 0.292, 1.248
    p = math.sinh(0.77475 / 2) ** 2
    s2 = math.sinh(x) ** 2
    dist = math.asinh(math.sqrt((p - s2) / (s2 + math.sin(y) ** 2)))
    threshold_box = pointbox((x, y, x, y, dist, 1.33, dist))
    d0 = b"K\x01D\x00" + struct.pack("<f", 1.0)
    require_clean(task(dirs["threshold-ok"], checker, threshold_box, d0))
    dst = dirs["threshold-high"]
    for file in ("models.hpp", "interval.hpp"):
        shutil.copyfile(here / file, dst / file)
    src = (here / "boxcheck.cpp").read_text()
    original = "constexpr D cutoff=0.7745, lower=0.104;"
    assert src.count(original) == 1
    (dst / "boxcheck.cpp").write_text(src.replace(original, "constexpr D cutoff=0.775, lower=0.104;"))
    raised = dst / "boxcheck"
    subprocess.run(["c++", "-std=c++17", "-O3", "-fno-fast-math", "-ffp-contract=off", "-pthread",
                    "-o", str(raised), str(dst / "boxcheck.cpp")], check=True)
    result = task(dst, raised, threshold_box, d0)
    assert result[0].returncode == 0 and "gap_D0=1" in result[1] and result[1].startswith("SKIP 0 ")
    report("raised-threshold", result, "The same D0 closure becomes an unresolved leaf at 0.775.")

    word = b"N\x02\x00\x03"  # f g^{-1}
    word_row = b"K\x01W\x00" + struct.pack("<ff", 1.0, 1.0)
    word_box = pointbox((0.2, 0.9, 0.2, 0.9, 0.01, 0.01, 0.01))
    require_clean(task(dirs["word-ok"], checker, word_box, word + word_row))
    result = task(dirs["word-deleted"], checker, word_box, word_row)
    assert result[0].returncode != 0 and b"missing word" in result[0].stderr
    report("removed-word", result, "The sole W row has no defined word.")

    tree = bytearray((base / "A1.top.cert").read_bytes())
    off = len(header()) + 2
    assert tree[off-2:off] == b"T\0" and struct.unpack_from("<d", tree, off)[0] == 0.0
    struct.pack_into("<d", tree, off, 0.001)
    dst = dirs["shifted-envelope"]
    run = subprocess.run([str(checker), "top", "A1", str(dst / "out"), "0"],
                         input=tree, cwd=dst, capture_output=True, check=False)
    assert run.returncode != 0 and b"does not enclose independent envelope" in run.stderr
    report("shifted-envelope", (run, ""), "The proposed root omits its low-x0 slab.")

    manifest = (base / "A1.endgame").read_text().splitlines(keepends=True)
    assert len(manifest) == 8
    for i, line in enumerate(manifest):
        box = tuple(map(float.fromhex, line.split()[2:]))
        good = dirs["endgame-ok"] / f"case{i}"
        good.mkdir()
        copied = good / "endgame"
        copied.write_text("".join(manifest))
        require_clean(task(good, checker, box, b"X", copied))
    box = tuple(map(float.fromhex, manifest[-1].split()[2:]))
    dropped = dirs["endgame-dropped"] / "endgame"
    dropped.write_text("".join(manifest[:-1]))
    result = task(dirs["endgame-dropped"], checker, box, b"X", dropped)
    assert result[0].returncode != 0 and b"eight boxes" in result[0].stderr
    report("dropped-endgame-box", result, "The gate rejects a seven-box manifest.")
    duplicate = dirs["endgame-duplicate"] / "endgame"
    duplicate.write_text("".join(manifest[:-1]) + manifest[0])
    result = task(dirs["endgame-duplicate"], checker, box, b"X", duplicate)
    assert result[0].returncode == 0 and "gap_unhandled_leaf=1" in result[1]
    report("dropped-endgame-box-with-duplicate", result,
           "Even with eight records, the geometric coverage gate rejects the omitted box.")
