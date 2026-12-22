# SPDX-License-Identifier: GPL-3.0-or-later
"""Small, fast checks of the port. The validation against LeafGen itself is
in validation/ (it needs GNU Octave and LeafGen's example data)."""

import numpy as np
import pytest

import leafgen
from leafgen.geometry import rotation_matrix
from leafgen.leaves import LeafModelTriangle

DEMO_LEAF = {
    "vertices": [[0.0, 0.0, 0.0], [-0.04, 0.02, 0.0], [0.0, 0.10, 0.0], [0.04, 0.02, 0.0]],
    "triangles": [[1, 2, 3], [1, 3, 4]],
    "petioleLengthLimits": [0.08, 0.10],
}


def example_qsm():
    # The 9-cylinder example tree built into LeafGen's QSMBCylindrical class.
    start = [[0, 0, 0], [0, 0, 1], [1, 0, 2], [0, 0, 1], [0, 1, 2],
             [0, 0, 1], [0, -1, 2], [0, 0, 1], [-1, 0, 2]]
    axis = [[0, 0, 1], [0.707, 0, 0.707], [1, 0, 0], [0, 0.707, 0.707], [0, 1, 0],
            [0, -0.707, 0.707], [0, -1, 0], [-0.707, 0, 0.707], [-1, 0, 0]]
    length = [1, 1.414, 1, 1.414, 1, 1.414, 1, 1.414, 1]
    radius = [0.3, 0.2, 0.1, 0.2, 0.1, 0.2, 0.1, 0.2, 0.1]
    parent = [0, 1, 2, 1, 4, 1, 6, 1, 8]
    branch = [1, 1, 1, 2, 2, 3, 3, 4, 4]
    return leafgen.QSMBCylindrical(start, axis, length, radius, parent, branch)


def target(inc="spherical"):
    return {
        "dTypeLADDh": "uniform", "pLADDh": [],
        "dTypeLADDd": "uniform", "pLADDd": [],
        "dTypeLADDc": "uniform", "pLADDc": [],
        "dTypeLODinc": inc, "fun_pLODinc": lambda h, d, c: [1, 2],
        "dTypeLODaz": "uniform", "fun_pLODaz": lambda h, d, c: [],
        "dTypeLSD": "normal", "fun_pLSD": lambda h, d, c: [0.004, 0.00025 ** 2],
    }


def test_rotation_matrix_is_orthonormal():
    u = np.array([1.0, 2.0, 2.0]) / 3
    R = rotation_matrix(u, 0.7)
    assert np.allclose(R @ R.T, np.eye(3))
    assert np.allclose(R @ u, u)


def test_leaf_base_area():
    lm = LeafModelTriangle(DEMO_LEAF["vertices"], DEMO_LEAF["triangles"])
    assert lm.base_area == pytest.approx(0.004)
    assert np.allclose(lm.base_dimensions, [0.08, 0.10, 0.0])


def test_cylinder_triangle_intersection():
    q = example_qsm()
    hit = np.array([[-1, 0, 0.5, 1, 0.1, 0.5, 0, 1, 0.6]], dtype=float)   # cuts the stem
    miss = np.array([[3, 3, 0.5, 3.1, 3, 0.5, 3, 3.1, 0.5]], dtype=float)
    assert q.block_triangle_intersection([0], hit)
    assert not q.block_triangle_intersection([0], miss)


def test_leaf_intersection():
    lm = LeafModelTriangle(DEMO_LEAF["vertices"], DEMO_LEAF["triangles"])
    o = np.zeros(3)
    lm.add_leaf(o, np.array([0, 1.0, 0]), np.array([0, 0, 1.0]), np.ones(3), 1, o)
    crossing = lm.triangles(np.array([0, 0.05, -0.03]), np.array([0, 0, 1.0]),
                            np.array([1.0, 0, 0]), np.ones(3))
    apart = lm.triangles(np.array([1.0, 1.0, 1.0]), np.array([0, 1.0, 0]),
                         np.array([0, 0, 1.0]), np.ones(3))
    assert lm.leaf_intersect([0], crossing)
    assert not lm.leaf_intersect([0], apart)


def test_generate_reaches_target_area():
    leaves, _ = leafgen.generate_foliage_qsm_direct(example_qsm(), target(), DEMO_LEAF, 2.0, seed=1)
    assert 2.0 <= leaves.leaf_area < 2.0 + 0.006
    assert np.all(leaves.leaf_normal[:, 2] >= 0)
    V, F = leaves.compute_geometry()
    assert V.shape == (4 * leaves.leaf_count, 3)
    assert F.shape == (2 * leaves.leaf_count, 3)


def test_spherical_inclination_mean():
    leaves, _ = leafgen.generate_foliage_qsm_direct(example_qsm(), target("spherical"), DEMO_LEAF,
                                                    3.0, seed=2, prevent_intersections=False)
    inc = np.arccos(np.clip(leaves.leaf_normal[:, 2], -1, 1))
    # spherical on [0, pi/2]: mean inclination 1 rad (57.3 degrees)
    assert abs(inc.mean() - 1.0) < 0.05


def test_leaf_neighbours_refreshed_after_cylinder_rejection(monkeypatch):
    """A collision in cell A, wood blocking B, then another retry in B."""
    from leafgen import direct

    cells = iter([(1, 1, 1)] + [(2, 1, 1)] * 6)
    hits = iter([False, True, False] + [True] * 4)
    q = example_qsm()
    lm = LeafModelTriangle(DEMO_LEAF["vertices"], DEMO_LEAF["triangles"])
    tested = []
    monkeypatch.setattr(q, "to_voxels", lambda *args: direct.CubeVoxelization(*args))
    monkeypatch.setattr(q, "block_triangle_intersection", lambda *args: next(hits))
    monkeypatch.setattr(direct.CubeVoxelization, "get_coordinates", lambda self, p: next(cells))
    monkeypatch.setattr(direct.CubeVoxelization, "get_neighbor_objects", lambda self, cc: [cc[0]])
    monkeypatch.setattr(lm, "leaf_intersect", lambda candidates, tris: tested.append(candidates) or True)
    direct.add_leaves_qsm(q, lm, np.ones((1, 3)), [1], np.array([[0., 1., 0.]]),
                          np.array([[0., 0., 1.]]), np.zeros((1, 3)), np.zeros((1, 3)), 1.,
                          np.random.default_rng(1))
    assert tested == [[1], [2]]
