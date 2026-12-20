# This file is part of leafgen-py, an unofficial Python port of LeafGen
# (https://github.com/InverseTampere/leafgen, release v1.0.0).
# LeafGen: Mönkkönen, Van den Broeck, Ali-Löytty, Calders and Raumonen (2025).
#
# Port of: src/qsm-direct-method/generate_foliage_qsm_direct.m,
# sample_leaf_sizes.m, sample_leaf_orientations.m, add_leaves_qsm.m and the
# leaf-property checks of check_inputs_direct.m.
#
# leafgen-py is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. It is distributed WITHOUT ANY WARRANTY; see LICENSE.

"""The QSM direct method: foliage placed straight onto QSM cylinders."""

from __future__ import annotations

import math

import numpy as np

from .cylinders import (calculate_compass_direction,
                        calculate_relative_distance_along_subbranch,
                        preprocess_cylinders)
from .distributions import (check_target_distributions, fun_leaf_area_density,
                            fun_leaf_orientation)
from .geometry import cross, rotation_matrix, safe_acos
from .leaves import LeafModelTriangle
from .qsm import QSMBCylindrical
from .voxel import CubeVoxelization

# The six alternative placements tried when a leaf intersects something:
# rotations about the leaf's side, direction and normal axes (add_leaves_qsm.m).
TRANSFORM_CONFIG = np.array([
    [1, 1, 1, 0, 0, np.pi / 4, 0, 0, 0],
    [1, 1, 1, 0, 0, -np.pi / 4, 0, 0, 0],
    [1, 1, 1, 0, np.pi / 6, 0, 0, 0, 0],
    [1, 1, 1, 0, -np.pi / 6, 0, 0, 0, 0],
    [1, 1, 1, np.pi / 6, 0, 0, 0, 0, 0],
    [1, 1, 1, -np.pi / 6, 0, 0, 0, 0, 0],
])


def _check_leaf_properties(lp: dict, total_leaf_area: float) -> None:
    v = np.asarray(lp["vertices"])
    t = np.asarray(lp["triangles"])
    if v.ndim != 2 or v.shape[1] != 3:
        raise ValueError("LeafProperties.vertices should have a size (nVertices x 3).")
    if t.ndim != 2 or t.shape[1] != 3:
        raise ValueError("LeafProperties.triangles should have a size (nTriangles x 3).")
    if t.max() > v.shape[0]:
        raise ValueError("LeafProperties.triangles refers to too large vertex indices.")
    pl = np.asarray(lp["petioleLengthLimits"], dtype=float).ravel()
    if np.any(pl < 0) or not np.all(pl == np.sort(pl)):
        raise ValueError("petioleLengthLimits can contain only positive values in ascending order.")
    if len(pl) != 2:
        raise ValueError("petioleLengthLimits can contain only two elements.")
    if total_leaf_area <= 0:
        raise ValueError("totalLeafArea has to be positive.")


def sample_leaf_sizes(base_area, cp, target, cyl_candidate_area, rng):
    """Leaf scale factors and (1-based) parent cylinders, cylinder by cylinder."""
    dtype = target["dTypeLSD"]
    fpar = target["fun_pLSD"]
    n_cyl = len(cyl_candidate_area)
    rel_h = cp["relative_height"]
    rel_d = cp["relative_distance_along_subbranch"]
    cdir = cp["compass_direction"]
    missing = np.array(cyl_candidate_area, dtype=float)
    scales: list[float] = []
    parents: list[int] = []
    i_cyl = 1
    while True:
        params = np.atleast_1d(np.asarray(fpar(rel_h[i_cyl - 1], rel_d[i_cyl - 1], cdir[i_cyl - 1]),
                                          dtype=float))
        if dtype == "constant":
            mean_area = params[0]
        elif dtype == "uniform":
            mean_area = (params[1] - params[0]) / 2   # as in the original
        elif dtype == "normal":
            mean_area = params[0]
        else:
            raise ValueError(f"unknown LSD type {dtype!r}")
        if missing[i_cyl - 1] >= mean_area:
            if dtype == "constant":
                a = params[0]
            elif dtype == "uniform":
                a = (params[1] - params[0]) * rng.random() + params[0]
            else:
                sd = math.sqrt(params[1])
                a = sd * rng.standard_normal() + params[0]
                while a <= 0:
                    a = sd * rng.standard_normal() + params[0]
            scales.append(math.sqrt(a / base_area))
            parents.append(i_cyl)
            missing[i_cyl - 1] -= a
        else:
            i_cyl += 1
        if i_cyl == n_cyl and missing[-1] < mean_area:
            break
    s = np.asarray(scales)
    return np.column_stack([s, s, s]), np.asarray(parents, dtype=np.int64)


def sample_leaf_orientations(cp, leaf_parent, target, lp, rng):
    pll = lp["petioleLengthLimits"]
    n_total = len(leaf_parent)
    leaf_dir = np.zeros((n_total, 3))
    leaf_nor = np.zeros((n_total, 3))
    pet_s = np.zeros((n_total, 3))
    pet_e = np.zeros((n_total, 3))
    n_cyl = len(cp["relative_height"])
    counts = np.bincount(leaf_parent, minlength=n_cyl + 1)
    i_leaf = 0
    z = np.array([0.0, 0.0, 1.0])
    for i_cyl in range(1, n_cyl + 1):
        nl = int(counts[i_cyl])
        if nl == 0:
            continue
        j = i_cyl - 1
        h, d, c = cp["relative_height"][j], cp["relative_distance_along_subbranch"][j], cp["compass_direction"][j]
        length = cp["length"][j]
        rad = cp["radius"][j]
        axis = cp["axis"][j] / np.linalg.norm(cp["axis"][j])
        inc = safe_acos(float(axis @ z))
        if float(axis @ z) > 0.999:
            az = 0.0
        else:
            axy = np.array([axis[0], axis[1], 0.0])
            axy = axy / np.linalg.norm(axy)
            a0 = safe_acos(float(axy[1]))
            az = a0 if axis[0] <= 0 else 2 * math.pi - a0
        p_inc = target["fun_pLODinc"](h, d, c)
        p_az = target["fun_pLODaz"](h, d, c)
        ld, ln, ps, pe = fun_leaf_orientation(length, rad, inc, az, nl, pll,
                                              target["dTypeLODinc"], target["dTypeLODaz"],
                                              p_inc, p_az, rng)
        sl = slice(i_leaf, i_leaf + nl)
        leaf_dir[sl] = ld
        leaf_nor[sl] = ln
        pet_s[sl] = ps + cp["start_point"][j]
        pet_e[sl] = pe + cp["start_point"][j]
        i_leaf += nl
    return leaf_dir, leaf_nor, pet_s, pet_e


def add_leaves_qsm(qsm: QSMBCylindrical, leaves: LeafModelTriangle, scale_f, parent,
                   leaf_dir, leaf_normal, pet_start, pet_end, total_leaf_area, rng):
    """Accept candidate leaves in order until the target area is reached,
    trying six alternative placements for a leaf that meets a cylinder or an
    accepted leaf."""
    max_leaf = float(np.max(scale_f)) * float(np.max(leaves.base_dimensions))
    # (squared length, as in the original)
    max_pet = float(np.max(np.sum((pet_end - pet_start) ** 2, axis=1)))
    tb = qsm.tree_limits
    minp = tb[0] - max_leaf - max_pet
    maxp = tb[1] + max_leaf + max_pet
    qvox = qsm.to_voxels(max_leaf, minp, maxp)
    lvox = CubeVoxelization(max_leaf, minp, maxp)
    n_tr = TRANSFORM_CONFIG.shape[0]
    n_cand = leaf_dir.shape[0]
    area_acc = 0.0
    jt = rng.permutation(n_tr)
    half_len = 0.5 * float(leaves.base_dimensions[1])
    cyl_nei: list[int] = []
    leaf_nei: list[int] = []
    tries = np.full(n_cand, -1, dtype=np.int64)
    for i in range(n_cand):
        if area_acc >= total_leaf_area:
            break
        last_cc = None
        compute_leaf_nei = True
        it_used = n_tr + 1
        for it in range(1, n_tr + 2):
            origin = pet_end[i]
            d = leaf_dir[i]
            nrm = leaf_normal[i]
            sc = scale_f[i]
            side = cross(d, nrm)
            compute_nei = False
            if it > 1:
                cfg = TRANSFORM_CONFIG[jt[it - 2]]
                if np.any(cfg[0:3] != 1):
                    sc = sc * cfg[0:3]
                if cfg[3]:
                    R = rotation_matrix(side, cfg[3])
                    d = R @ d
                    nrm = R @ nrm
                if cfg[4]:
                    R = rotation_matrix(d, cfg[4])
                    nrm = R @ nrm
                if cfg[5]:
                    R = rotation_matrix(nrm, cfg[5])
                    d = R @ d
                if np.any(cfg[6:9] != 0):
                    origin = origin + cfg[6:9]
            cen = origin + half_len * sc[1] * d
            tris = leaves.triangles(origin, d, nrm, sc)
            cc = lvox.get_coordinates(cen)
            if it == 1:
                compute_nei = True
                last_cc = cc
            elif cc != last_cc:
                compute_nei = True
                last_cc = cc
            if compute_nei:
                cyl_nei = qvox.get_neighbor_objects(cc)
            if cyl_nei and qsm.block_triangle_intersection(cyl_nei, tris):
                continue
            if compute_nei or compute_leaf_nei:
                leaf_nei = lvox.get_neighbor_objects(cc)
                compute_leaf_nei = False
            if leaf_nei and leaves.leaf_intersect(leaf_nei, tris):
                continue
            if safe_acos(float(nrm[2])) > math.pi / 2:
                nrm = -nrm
            idx, a = leaves.add_leaf(origin, d, nrm, sc, parent[i], pet_start[i], tris)
            lvox.add_object_by_cc(cc, idx)
            area_acc += a
            it_used = it
            break
        tries[i] = it_used - 1
    leaves.configs_tried = tries
    return leaves


def generate_foliage_qsm_direct(qsm, target: dict, leaf_properties: dict, total_leaf_area: float,
                                prevent_intersections: bool = True, oversampling_factor: float = 2,
                                seed=None, rng: np.random.Generator | None = None):
    """Generate foliage on a cylinder QSM with LeafGen's QSM direct method.

    Parameters follow LeafGen's ``generate_foliage_qsm_direct``:
    ``target`` holds dTypeLADDh/pLADDh, dTypeLADDd/pLADDd, dTypeLADDc/pLADDc,
    dTypeLODinc/fun_pLODinc, dTypeLODaz/fun_pLODaz and dTypeLSD/fun_pLSD
    (the fun_* entries are callables of relative height, relative distance
    along the sub-branch and compass direction); ``leaf_properties`` holds
    ``vertices``, ``triangles`` (1-based) and ``petioleLengthLimits``.
    Phyllotaxis and a user petiole-direction distribution are not ported.

    Returns (leaves, qsm).
    """
    if rng is None:
        rng = np.random.default_rng(seed)
    if isinstance(qsm, QSMBCylindrical):
        Q = qsm
    elif isinstance(qsm, dict):
        Q = QSMBCylindrical.from_struct(qsm)
    else:
        raise TypeError("qsm should be a QSMBCylindrical or a TreeQSM-style dict")
    lp = dict(leaf_properties)
    if "twigLengthLimits" in lp:
        lp["petioleLengthLimits"] = lp.pop("twigLengthLimits")
    check_target_distributions(target)
    _check_leaf_properties(lp, total_leaf_area)
    if not oversampling_factor > 1:
        raise ValueError("OverSamplingFactor should be a scalar above the value of 1.")

    labels = ("relative_height", "relative_position", "branch_order", "axis", "length",
              "radius", "is_last", "start_point", "branch_index", "index_in_branch")
    cp0 = Q.get_block_properties(labels)
    cp, original_index = preprocess_cylinders(cp0, [0, 0.1], "relative branch")
    cp["relative_distance_along_subbranch"] = calculate_relative_distance_along_subbranch(cp)
    cp["compass_direction"] = calculate_compass_direction(cp)

    rel_area = fun_leaf_area_density(cp, target, rng)
    init = LeafModelTriangle(lp["vertices"], lp["triangles"])
    cand_area = oversampling_factor * total_leaf_area
    cyl_cand = cand_area * rel_area

    scale_f, parent_pp = sample_leaf_sizes(init.base_area, cp, target, cyl_cand, rng)
    ldir, lnor, ps, pe = sample_leaf_orientations(cp, parent_pp, target, lp, rng)

    order = rng.permutation(scale_f.shape[0])
    scale_f = scale_f[order]
    ldir = ldir[order]
    lnor = lnor[order]
    ps = ps[order]
    pe = pe[order]
    # As in the original, the parent indices are mapped from the
    # un-permuted list (the parent is metadata only; geometry is unaffected).
    parent = original_index[parent_pp - 1]

    leaves = LeafModelTriangle(lp["vertices"], lp["triangles"])
    if prevent_intersections:
        add_leaves_qsm(Q, leaves, scale_f, parent, ldir, lnor, ps, pe, total_leaf_area, rng)
    else:
        total = 0.0
        n = scale_f.shape[0]
        i = 0
        while total < total_leaf_area and i < n - 1:
            leaves.add_leaf(pe[i], ldir[i], lnor[i], scale_f[i], 1, ps[i])
            total += scale_f[i, 0] ** 2 * leaves.base_area
            i += 1
    return leaves, Q
