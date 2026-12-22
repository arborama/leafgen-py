# SPDX-License-Identifier: GPL-3.0-or-later
"""Port runs on LeafGen's example tree with the settings of main_qsm_direct.m.

Usage: python -I validation/run_port_demo.py <leafgen src dir> <seed> <out.npz> [variant]

variant (optional):
  f1 QSM.mat AREA [FACTOR]  Wytham validation with spherical inclination
  no_prevention   leaves placed without the intersection checks
  uniform_inc     uniform instead of de Wit leaf inclination

The settings below are copied from LeafGen v1.0.0's demo script
src/main_qsm_direct.m (the same values as run_reference_demo.m).
"""

import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import leafgen  # noqa: E402

DEMO_LEAF_PROPERTIES = {
    "vertices": [[0.0, 0.0, 0.0], [-0.04, 0.02, 0.0], [0.0, 0.10, 0.0], [0.04, 0.02, 0.0]],
    "triangles": [[1, 2, 3], [1, 3, 4]],
    "petioleLengthLimits": [0.08, 0.10],
}
DEMO_TARGET = {
    "dTypeLADDh": "beta", "pLADDh": [22, 3],
    "dTypeLADDd": "weibull", "pLADDd": [3.3, 2.8],
    "dTypeLADDc": "vonmises", "pLADDc": [5 / 4 * np.pi, 0.1],
    "dTypeLODinc": "dewit", "fun_pLODinc": lambda h, d, c: [1, 2],
    "dTypeLODaz": "uniform", "fun_pLODaz": lambda h, d, c: [],
    "dTypeLSD": "normal", "fun_pLSD": lambda h, d, c: [0.004, 0.00025 ** 2],
}
DEMO_TOTAL_LEAF_AREA = 50


def main(srcdir: str, seed: int, out: str, variant: str = "", *args) -> None:
    filename = Path(srcdir) / "example-data" / "ExampleQSM.mat"
    total = DEMO_TOTAL_LEAF_AREA
    target = dict(DEMO_TARGET)
    factor = 2
    prevent = True
    if variant == "f1":
        filename, area, *extra = args
        if extra:
            (factor,) = map(int, extra)
        total = float(area)
        target.update(dTypeLODinc="spherical", fun_pLODinc=lambda h, d, c: [])
    elif variant == "no_prevention":
        prevent = False
    elif variant == "uniform_inc":
        target["dTypeLODinc"] = "uniform"
    elif variant:
        raise ValueError(variant)
    qsm = leafgen.QSMBCylindrical.from_mat(str(filename))
    t0 = time.time()
    leaves, _ = leafgen.generate_foliage_qsm_direct(qsm, target, DEMO_LEAF_PROPERTIES,
                                                    total, seed=seed,
                                                    prevent_intersections=prevent,
                                                    oversampling_factor=factor)
    el = time.time() - t0
    arr = leafgen.leaves_to_arrays(leaves)
    arr["seed"] = seed
    arr["elapsed_s"] = el
    arr["port_version"] = leafgen.__version__
    arr["variant"] = variant
    if variant == "f1":
        arr["oversampling_factor"] = factor
        arr["requested_area"] = total
        arr["candidates"] = len(leaves.configs_tried)
        arr["attempted"] = np.count_nonzero(leaves.configs_tried >= 0)
    np.savez_compressed(out, **arr)
    print(f"seed {seed}: {leaves.leaf_count} leaves, area {leaves.leaf_area:.6f}, {el:.1f} s")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3], *sys.argv[4:])
