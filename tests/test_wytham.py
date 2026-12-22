# SPDX-License-Identifier: GPL-3.0-or-later
"""Small synthetic checks of the validation inputs, never scored trees."""

from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.io import savemat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation"))
import compare
import run_wytham
from leafgen import QSMBCylindrical


def test_cylinder_conversion(tmp_path):
    raw, dest = tmp_path / "old.mat", tmp_path / "new.mat"
    cib = np.empty((2, 1), dtype=object)
    cib[0, 0], cib[1, 0] = [1, 2], [3]
    m = dict(
        Sta=[[10, 11, -3], [10, 11, -2], [10, 11, -1]],
        Axe=[[0, 0, 1], [0, 0, 1], [1, 0, 0]],
        Rad=[[0.1], [0.09], [0.04]],
        Len=np.ones((3, 1)),
        CPar=[[0], [1], [2]],
        Added=[[0], [0], [1]],
        BoC=[[1, 0, 1], [1, 0, 2], [2, 1, 1]],
        CiB=cib,
    )
    savemat(raw, m)
    assert run_wytham.convert(raw, dest) == 3
    q = QSMBCylindrical.from_mat(dest)
    np.testing.assert_array_equal(q.cylinder_start_point, m["Sta"])
    np.testing.assert_array_equal(q.cylinder_added, [False, False, True])
    m["CPar"][1] = [3]
    savemat(raw, m)
    with pytest.raises(ValueError, match="topology"):
        run_wytham.convert(raw, dest)


def test_spherical_still_checks_other_targets():
    demo, f1 = [compare.target_cdfs(k, None) for k in ("demo", "f1")]
    assert set(f1) == set(demo) == {"inclination", "rel_height", "azimuth", "leaf_area"}
    x = np.array([0.0, np.pi / 3, np.pi / 2])
    np.testing.assert_allclose(f1["inclination"](x), [0.0, 0.5, 1.0])
    for k in ("rel_height", "azimuth", "leaf_area"):
        np.testing.assert_array_equal(f1[k](x), demo[k](x))


def test_require_all_seeds():
    with pytest.raises(ValueError, match="seeds"):
        compare.check_f1_seeds([{"seed": 1}] * 10, [{"seed": s} for s in range(101, 111)])
    for r, p in ((1, 101), (301, 401)):
        compare.check_f1_seeds([{"seed": r + i} for i in range(10)], [{"seed": p + i} for i in range(10)])
    with pytest.raises(ValueError, match="seeds"):                          # the two sets may not be mixed
        compare.check_f1_seeds([{"seed": 1 + i} for i in range(10)], [{"seed": 401 + i} for i in range(10)])


def test_factor_and_area_must_match():
    original = {"oversampling_factor": 2, "requested_area": None}
    new = {"oversampling_factor": 8, "requested_area": 50.0}
    assert compare.check_f1_settings([original, original], 50.0) == 2
    assert compare.check_f1_settings([new, new], 50.0) == 8
    with pytest.raises(ValueError, match="factors"):
        compare.check_f1_settings([original, new], 50.0)
    with pytest.raises(ValueError, match="area"):
        compare.check_f1_settings([new, dict(new, requested_area=None)], 50.0)
    with pytest.raises(ValueError, match="area"):
        compare.check_f1_settings([new], 51.0)
