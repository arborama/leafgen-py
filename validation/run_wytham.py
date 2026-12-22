# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the five-tree development comparison. See WYTHAM.md for inputs and settings."""

from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.io import loadmat, savemat

HERE = Path(__file__).resolve().parent
WORK = Path.cwd()
OCTAVE = WORK.parent / "leafgen_octave"
SOURCE = WORK.parent / "leafgen_src"
PILOT = ["927e", "416a", "1390b", "1179", "727"]
sys.path.insert(0, str(HERE.parent / "src"))
from leafgen import QSMBCylindrical  # noqa: E402


def convert(raw, dest):
    """TreeQSM legacy arrays to the struct accepted by both implementations."""
    m = loadmat(raw)
    c = {
        name: m[key]
        for name, key in zip(
            ("start", "axis", "length", "radius", "parent", "added"),
            ("Sta", "Axe", "Len", "Rad", "CPar", "Added"),
        )
    }
    c["branch"] = m["BoC"][:, :1].astype(float)
    n = len(c["start"])
    for name, a in c.items():
        width = 3 if name in ("start", "axis") else 1
        if a.shape != (n, width) or not np.isfinite(a).all():
            raise ValueError(name)
    p = c["parent"].ravel()
    if (
        not n
        or np.count_nonzero(p == 0) != 1
        or not np.all((p >= 0) & (p <= np.arange(n)))
        or np.any(p != np.floor(p))
        or np.any(c["length"] <= 0)
        or np.any(c["radius"] <= 0)
    ):
        raise ValueError("invalid cylinder topology or dimensions")
    np.testing.assert_allclose(np.linalg.norm(c["axis"], axis=1), 1, atol=1e-6)
    for i, ix in enumerate(m["CiB"].ravel(), 1):
        np.testing.assert_array_equal(np.where(c["branch"].ravel() == i)[0] + 1, ix.ravel())
    dest = Path(dest)
    tmp = dest.with_suffix(".partial.mat")
    savemat(tmp, {"QSM": {"cylinder": c}})
    q = QSMBCylindrical.from_mat(tmp)
    np.testing.assert_array_equal(q.cylinder_branch_order, m["BoC"][:, 1])
    np.testing.assert_array_equal(q.cylinder_index_in_branch, m["BoC"][:, 2])
    tmp.replace(dest)
    return n


def verify_inputs(factor=2, seeds=(1, 101)):
    rows = json.loads(Path("raw/pilot.json").read_text())
    if [r["id"] for r in rows] != PILOT or any(r["group"] != "development" for r in rows):
        raise ValueError("expected the five development trees only")
    for repo in (SOURCE, OCTAVE):
        head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo).strip()
        if head != b"186efb82efe69fef190fa14625f0110ee4d857ba":
            raise ValueError("expected LeafGen v1.0.0")
        patch = (HERE / "octave/leafgen-v1.0.0-octave-compat.patch").read_bytes()
        if subprocess.check_output(["git", "diff", "HEAD"], cwd=repo) != (patch if repo == OCTAVE else b""):
            raise ValueError("unexpected LeafGen changes")
    files = [
        HERE / "run_port_demo.py",
        HERE / "octave/run_reference_demo.m",
        *sorted((HERE.parent / "src/leafgen").glob("*.py")),
    ]
    stamp = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    stamp["pilot"] = rows
    stamp["oversampling_factor"] = factor
    if seeds != (1, 101):  # the first runs' records have no seeds field
        stamp["first_seeds"] = {"octave": seeds[0], "python": seeds[1]}
    lock = Path("inputs.json")
    if lock.exists() and json.loads(lock.read_text()) != stamp:
        raise ValueError("changed inputs, use a fresh work directory")
    if not lock.exists():
        if any(list(Path(k).glob("ref*.mat")) or list(Path(k).glob("port*.npz")) for k in PILOT):
            raise ValueError("refusing untracked runs in a new work directory")
    for row in rows:
        key = row["id"]
        raw = Path("raw") / (key + ".mat")
        if hashlib.sha256(raw.read_bytes()).hexdigest() != row["sha256"]:
            raise ValueError(key)
        folder = WORK / key
        folder.mkdir(exist_ok=True)
        print(key, convert(raw, folder / "qsm.mat"), "cylinders", flush=True)
    lock.write_text(json.dumps(stamp, indent=2))
    return rows


def seed_run(row, seed, factor=2, ref=False):
    key = row["id"]
    folder = WORK / key
    qsm = folder / "qsm.mat"
    area = row["area"]
    out = folder / (f"ref{seed:02}.mat" if ref else f"port{seed}.npz")
    temp = out.with_name("partial-" + out.name)
    if not out.exists():
        if ref:

            def quote(path):
                return str(path).replace("'", "''")

            expr = (
                f"run_reference_demo('{quote(OCTAVE / 'src')}', {seed}, "
                f"'{quote(temp)}', '{quote(qsm)}', {area}, {factor})"
            )
            cmd = ["octave-cli", "--no-init-file", "--eval", expr]
        else:
            cmd = [
                sys.executable,
                "-I",
                HERE / "run_port_demo.py",
                SOURCE / "src",
                str(seed),
                temp,
                "f1",
                qsm,
                str(area),
                str(factor),
            ]
        with out.with_suffix(".log").open("w") as log:
            subprocess.run(cmd, cwd=HERE / "octave", stdout=log, stderr=subprocess.STDOUT, check=True)
    data = temp if not out.exists() else out
    if ref:
        record = loadmat(data, variable_names=["seed", "oversampling_factor", "requested_area"])
        got = tuple(record[name].item() for name in ("seed", "oversampling_factor", "requested_area"))
    else:
        with np.load(data) as record:
            got = tuple(record[name].item() for name in ("seed", "oversampling_factor", "requested_area"))
    if got != (seed, factor, area):
        raise ValueError(data)
    if data == temp:
        temp.replace(out)
    print(key, out.name, "ready", flush=True)
    return row


def compare(row):
    folder = WORK / row["id"]
    if len(list(folder.glob("ref*.mat"))) != 10 or len(list(folder.glob("port*.npz"))) != 10:
        raise ValueError("need exactly 10 runs per implementation")
    temp = folder / "comparison.tmp"
    subprocess.run(
        [
            sys.executable,
            "-I",
            HERE / "compare.py",
            "--qsm",
            folder / "qsm.mat",
            "--targets",
            "f1",
            "--total-area",
            str(row["area"]),
            "--ref",
            folder / "ref*.mat",
            "--port",
            folder / "port*.npz",
            "--label",
            row["id"],
            "--out",
            temp,
        ],
        check=True,
    )
    temp.replace(folder / "comparison.json")


def main():
    os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--factor", type=int, default=2, help="LeafGen OverSamplingFactor for both arms")
    parser.add_argument("--ref-seed", type=int, default=1, help="first of the ten Octave seeds")
    parser.add_argument("--port-seed", type=int, default=101, help="first of the ten Python seeds")
    args = parser.parse_args()
    if args.factor < 2:
        parser.error("factor must be an integer above one")
    seeds = (args.ref_seed, args.port_seed)
    rows = verify_inputs(args.factor, seeds)
    if args.prepare:
        return
    # Check the Octave installation before starting either batch.
    subprocess.run(
        ["octave-cli", "--no-init-file", "--eval", "assert(exist('fullfile','file')); disp(OCTAVE_VERSION);"],
        check=True,
    )
    done = dict.fromkeys(PILOT, 0)
    with ThreadPoolExecutor(12) as ref, ThreadPoolExecutor(2) as port:
        tasks = [
            pool.submit(seed_run, row, first + i, args.factor, pool is ref)
            for pool, first in zip((ref, port), seeds)
            for row in sorted(rows, key=lambda x: (x["id"] != "1390b", -x["area"]))
            for i in range(10)
        ]
        for future in as_completed(tasks):
            row = future.result()
            done[row["id"]] += 1
            if done[row["id"]] == 20:
                compare(row)
    result = {key: json.loads((WORK / key / "comparison.json").read_text())["pass"] for key in PILOT}
    Path("summary.json").write_text(json.dumps(result, indent=2))
    print("Overall pass", all(result.values()), flush=True)


if __name__ == "__main__":
    main()
