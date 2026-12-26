# SPDX-License-Identifier: GPL-3.0-or-later
"""Score the published outputs of the run of record again and hold every number against results/record_*.json.

    python -I validation/rescore_record.py OUTPUTS [ExampleQSM.mat]

OUTPUTS is the unpacked archive of validation/OUTPUTS.md. ExampleQSM.mat is LeafGen v1.0.0's src/example-data/ExampleQSM.mat;
without it the example tree is left out. File paths are the only thing not compared."""
import hashlib
import json
import math
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare  # noqa: E402

TREES = ("927e", "416a", "1390b", "1179", "727")


def differences(a, b, at=""):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(a.keys() | b.keys()):
            if not at and k in ("ref_files", "port_files"):
                continue
            yield from differences(a.get(k), b.get(k), f"{at}/{k}")
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            yield from differences(x, y, f"{at}/{i}")
    elif isinstance(a, float) and isinstance(b, (int, float)) and not isinstance(b, bool):
        if not math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12):
            yield f"{at}: {a} here, {b} in the record"
    elif a != b:
        yield f"{at}: {a} here, {b} in the record"


def main():
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    root = Path(sys.argv[1]).resolve()
    listed = [line.split() for line in (HERE / "results/record_outputs.sha256").read_text().splitlines()]
    wrong = [n for h, n in listed if not (root / n).is_file() or hashlib.sha256((root / n).read_bytes()).hexdigest() != h]
    print(f"{len(listed) - len(wrong)} of {len(listed)} outputs match their sha256")
    if wrong:
        raise SystemExit("missing or changed: " + ", ".join(wrong))
    jobs = [(f"wytham_{t}", root / "record_wytham" / t / "qsm.mat", "f1", root / "record_wytham" / t / "ref*.mat", root / "record_wytham" / t / "port*.npz") for t in TREES]
    if len(sys.argv) == 3:
        jobs.insert(0, ("demo", Path(sys.argv[2]), "demo", root / "record_demo/ref_out/demo_seed*.mat", root / "record_demo/port_out/demo_seed*.npz"))
    bad = 0
    with tempfile.TemporaryDirectory() as tmp:
        for name, qsm, targets, ref, port in jobs:
            record = json.loads((HERE / f"results/record_{name}.json").read_text())
            out = Path(tmp) / f"{name}.json"
            compare.main(["--qsm", str(qsm), "--targets", targets, "--total-area", repr(record["total_area"]["set"]), "--ref", str(ref), "--port", str(port),
                          "--label", record["label"], "--out", str(out)])
            d = list(differences(json.loads(out.read_text()), record))
            bad += bool(d)
            print(name, "as in the record" if not d else "NOT as in the record:\n  " + "\n  ".join(d[:20]), flush=True)
    raise SystemExit(bool(bad))


if __name__ == "__main__":
    main()
