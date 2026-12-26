# SPDX-License-Identifier: GPL-3.0-or-later
"""Score the published outputs of the run of record again and hold every number against results/record_*.json.

    python -I validation/rescore_record.py OUTPUTS [ExampleQSM.mat]

OUTPUTS is the unpacked archive of validation/OUTPUTS.md. ExampleQSM.mat is LeafGen v1.0.0's src/example-data/ExampleQSM.mat;
without it the example tree is not scored. File paths are the only thing not compared."""
import hashlib
import json
import math
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare  # noqa: E402

# sha256 of the cylinders each tree was scored on
QSM = {
    "927e": "4e273d8b40a1209c1557006811439e330a11520b5c239a68ced6f6ac9fff217c",
    "416a": "9474a89b8e8225803d02511c9401f654e87089b772e11b20e19d8c9d97b36fda",
    "1390b": "7aba0fc5acde8916993b82aacc25cb3940828dd65f9f220b2f97d47ed63d9444",
    "1179": "cd63538335f51d55d420b7ade0ba04f755ea6cfdd428061acce546e6b4e60417",
    "727": "a895d894d2d0b460364c49202c96c55d2705ab2e5c5a59370a68430044212857",
}
EXAMPLE = "37bd4ac8b8de07993d81c63cf2a0244634f653ced03346350af93af4baf5b85f"


def matches(path, sha256):
    return path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == sha256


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
    wrong = [n for h, n in listed if not matches(root / n, h)]
    print(f"{len(listed) - len(wrong)} of {len(listed)} outputs match their sha256")
    wrong += [f"record_wytham/{t}/qsm.mat" for t, h in QSM.items() if not matches(root / "record_wytham" / t / "qsm.mat", h)]
    if len(sys.argv) == 3 and not matches(Path(sys.argv[2]), EXAMPLE):
        wrong.append(sys.argv[2])
    if wrong:
        raise SystemExit("missing or changed: " + ", ".join(wrong))
    jobs = [(f"wytham_{t}", root / "record_wytham" / t / "qsm.mat", "f1", root / "record_wytham" / t / "ref*.mat", root / "record_wytham" / t / "port*.npz") for t in QSM]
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
    if len(sys.argv) == 2:
        print("example tree NOT scored: give LeafGen v1.0.0's ExampleQSM.mat as the second argument")
    raise SystemExit(bool(bad))


if __name__ == "__main__":
    main()
