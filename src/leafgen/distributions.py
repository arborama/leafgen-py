# This file is part of leafgen-py, an unofficial Python port of LeafGen
# (https://github.com/InverseTampere/leafgen, release v1.0.0).
# LeafGen: Mönkkönen, Van den Broeck, Ali-Löytty, Calders and Raumonen (2025).
#
# Port of: src/common-functions/fun_leaf_area_density.m,
# src/common-functions/generate_bin_edges.m,
# src/common-functions/fun_leaf_orientation.m (without phyllotaxis and
# without a user petiole-direction distribution) and the distribution checks
# of src/qsm-direct-method/check_inputs_direct.m.
#
# leafgen-py is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. It is distributed WITHOUT ANY WARRANTY; see LICENSE.

"""Leaf area density (LADD), leaf orientation (LOD) and leaf size (LSD)."""

from __future__ import annotations

import math

import numpy as np
from scipy.special import beta as beta_fn
from scipy.special import betaincinv, i0

from .geometry import cross, norm, rotation_matrix

LADD_HD_TYPES = ("uniform", "polynomial", "polynomialmixture", "weibull",
                 "weibullmixture", "beta", "betamixture")
LADD_C_TYPES = ("uniform", "vonmises", "vonmisesmixture")
LOD_INC_TYPES = ("uniform", "spherical", "dewit", "beta", "constant")
LOD_AZ_TYPES = ("uniform", "vonmises", "constant")
LSD_TYPES = ("constant", "uniform", "normal")


def _fun_beta(x, a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return (1 / beta_fn(a, b)) * np.power(x, a - 1) * np.power(1 - x, b - 1)


def _fun_weibull(x, l, k):
    with np.errstate(divide="ignore", invalid="ignore"):
        return (k / l) * np.power(x / l, k - 1) * np.exp(-np.power(x / l, k))


def _fun_vonmises(x, m, k):
    return np.exp(k * np.cos(np.asarray(x) - m)) / (2 * np.pi * i0(k))


def _density_hd(dtype: str, p):
    p = np.asarray(p, dtype=float).ravel()
    if dtype == "uniform":
        return lambda x: np.ones_like(np.asarray(x, dtype=float))
    if dtype == "polynomial":
        return lambda x: np.polyval(p, x)
    if dtype == "polynomialmixture":
        nP = (len(p) - 1) // 2
        p1, p2, w = p[:nP], p[nP:2 * nP], p[-1]
        return lambda x: w * np.polyval(p1, x) + (1 - w) * np.polyval(p2, x)
    if dtype == "weibull":
        return lambda x: _fun_weibull(x, p[0], p[1])
    if dtype == "weibullmixture":
        return lambda x: p[4] * _fun_weibull(x, p[0], p[1]) + (1 - p[4]) * _fun_weibull(x, p[2], p[3])
    if dtype == "beta":
        return lambda x: _fun_beta(x, p[0], p[1])
    if dtype == "betamixture":
        return lambda x: p[4] * _fun_beta(x, p[0], p[1]) + (1 - p[4]) * _fun_beta(x, p[2], p[3])
    raise ValueError(f"unknown LADD distribution type {dtype!r}")


def _density_c(dtype: str, p):
    p = np.asarray(p, dtype=float).ravel()
    if dtype == "uniform":
        return lambda x: 1 / (2 * np.pi) * np.ones_like(np.asarray(x, dtype=float))
    if dtype == "vonmises":
        return lambda x: _fun_vonmises(x, p[0], p[1])
    if dtype == "vonmisesmixture":
        return lambda x: p[4] * _fun_vonmises(x, p[0], p[1]) + (1 - p[4]) * _fun_vonmises(x, p[2], p[3])
    raise ValueError(f"unknown LADD compass distribution type {dtype!r}")


def generate_bin_edges(interval, n_bins: int) -> np.ndarray:
    """Equal-width bin edges (the only partition the direct method uses)."""
    return np.linspace(interval[0], interval[1], n_bins + 1)


def _bin_areas(edges, f, fix_inf: bool) -> np.ndarray:
    n = len(edges) - 1
    areas = np.zeros(n)
    for i in range(n):
        xx = np.linspace(edges[i], edges[i + 1], 1000)
        yy = np.asarray(f(xx), dtype=float).copy()
        if fix_inf:
            if yy[0] == np.inf:
                yy[0] = yy[1] + (yy[1] - yy[2])
            if yy[-1] == np.inf:
                yy[-1] = yy[-2] + (yy[-2] - yy[-3])
        areas[i] = np.trapezoid(yy, xx) if hasattr(np, "trapezoid") else np.trapz(yy, xx)
    return areas / areas.sum()


def _bin_index(values, edges) -> np.ndarray:
    """1-based bin index with the original's rule: smallest k with v <= edge(k+1)."""
    values = np.asarray(values, dtype=float)
    k = np.searchsorted(edges[1:], values, side="left")
    if np.any(k >= len(edges) - 1):
        raise ValueError("value above the last bin edge (the original would fail here)")
    return k + 1


def _relative_distance_from_base(branch_index, cyl_length) -> np.ndarray:
    n = len(branch_index)
    out = np.zeros(n)
    for ib in range(1, int(np.max(branch_index)) + 1):
        idx = np.flatnonzero(branch_index == ib)
        if idx.size == 0:
            continue
        cum = np.cumsum(cyl_length[idx])
        out[idx] = cum / cum[-1]
    return out


def fun_leaf_area_density(cp: dict, target: dict, rng: np.random.Generator) -> np.ndarray:
    """Relative leaf area of every cylinder from the LADD (sums to 1)."""
    f_h = _density_hd(target["dTypeLADDh"], target["pLADDh"])
    f_d = _density_hd(target["dTypeLADDd"], target["pLADDd"])
    f_c = _density_c(target["dTypeLADDc"], target["pLADDc"])
    rel_h = cp["relative_height"]
    start = cp["start_point"]
    bidx = cp["branch_index"]
    clen = cp["length"]
    cax = cp["axis"]
    n = len(rel_h)
    # The original tests for fields 'nBins_h' etc. but reads 'nBinsLADDh';
    # both are honoured the same way here.
    nb_h = int(target["nBinsLADDh"]) if "nBins_h" in target else 10
    nb_d = int(target["nBinsLADDd"]) if "nBins_d" in target else 10
    nb_c = int(target["nBinsLADDc"]) if "nBins_c" in target else 10

    e_h = generate_bin_edges((0, 1), nb_h)
    a_h = _bin_areas(e_h, f_h, True)
    bin_h = _bin_index(rel_h, e_h)

    rel_d = _relative_distance_from_base(bidx, clen)
    e_d = generate_bin_edges((0, 1), nb_d)
    a_d = _bin_areas(e_d, f_d, True)
    bin_d = _bin_index(rel_d, e_d)

    mid = start + 0.5 * clen[:, None] * cax
    xy0 = mid[:, :2].mean(axis=0)
    cdir = np.zeros((n, 2))
    for j in range(n):
        v = mid[j, :2] - xy0
        if math.hypot(v[0], v[1]) < 1e-6:
            t = rotation_matrix([0, 0, 1], rng.random() * 2 * np.pi) @ np.array([0.0, 1, 0])
            cdir[j] = t[:2] / np.linalg.norm(t[:2])
        else:
            cdir[j] = v / math.hypot(v[0], v[1])
    north = np.array([0.0, 1.0])
    ang = np.arccos(np.clip(cdir @ north, -1, 1))
    phi = np.where(cdir[:, 0] <= 0, ang, 2 * np.pi - ang)
    e_a = generate_bin_edges((0, 2 * np.pi), nb_c)
    a_a = _bin_areas(e_a, f_c, False)
    bin_a = _bin_index(phi, e_a)

    block = np.zeros(n)
    key = (bin_h - 1) * (nb_d * nb_c) + (bin_d - 1) * nb_c + (bin_a - 1)
    sums = np.bincount(key, weights=clen, minlength=nb_h * nb_d * nb_c)
    with np.errstate(invalid="ignore", divide="ignore"):
        block = a_h[bin_h - 1] * a_d[bin_d - 1] * a_a[bin_a - 1] * (clen / sums[key])
    return block / block.sum()


# --------------------------------------------------------------- orientation

def _dewit(x, a, b):
    return (1 + a * np.cos(b * x)) / (np.pi / 2 + (a / b) * np.sin(b * np.pi / 2))


def fun_leaf_orientation(length, radius, inc, az, n_leaves, petiole_length_limits,
                         dtype_inc, dtype_az, p_inc, p_az, rng: np.random.Generator):
    """Leaf directions, normals and petiole start/end points on one cylinder.

    Port of fun_leaf_orientation.m for the case without phyllotaxis and
    without a user-given petiole direction distribution. Coordinates are
    relative to the cylinder start point.
    """
    p_inc = np.asarray(p_inc, dtype=float).ravel() if p_inc is not None else np.zeros(0)
    p_az = np.asarray(p_az, dtype=float).ravel() if p_az is not None else np.zeros(0)
    rand = rng.random

    if dtype_inc == "uniform":
        f_inc = lambda x: 2 / np.pi  # noqa: E731
        max_f_inc = 2 / np.pi
        inc_mode = "rejection"
    elif dtype_inc == "spherical":
        inc_mode = "inverse"
        F_inc_inv = lambda y: math.acos(1 - y)  # noqa: E731
    elif dtype_inc == "dewit":
        a, b = p_inc[0], p_inc[1]
        f_inc = lambda x: _dewit(x, a, b)  # noqa: E731
        max_f_inc = float(np.max(_dewit(np.array([0, 1, 2, 3]) * (np.pi / b), a, b)))
        inc_mode = "rejection"
    elif dtype_inc == "beta":
        inc_mode = "inverse"
        F_inc_inv = lambda y: (np.pi / 2) * float(betaincinv(p_inc[0], p_inc[1], y))  # noqa: E731
    elif dtype_inc == "constant":
        inc_mode = "constant"
    else:
        raise ValueError(f"unknown LOD inclination type {dtype_inc!r}")

    if dtype_az == "uniform":
        f_az = lambda x: 1 / (2 * np.pi)  # noqa: E731
        max_f_az = 1 / (2 * np.pi)
        az_mode = "rejection"
    elif dtype_az == "vonmises":
        f_az = lambda x: float(_fun_vonmises(x, p_az[0], p_az[1]))  # noqa: E731
        max_f_az = float(_fun_vonmises(p_az[0], p_az[0], p_az[1]))
        az_mode = "rejection"
    elif dtype_az == "constant":
        az_mode = "constant"
    else:
        raise ValueError(f"unknown LOD azimuth type {dtype_az!r}")

    cyl_axis = np.array([math.sin(inc) * math.cos(az + math.pi / 2),
                         math.sin(inc) * math.sin(az + math.pi / 2),
                         math.cos(inc)])
    leaf_dir = np.zeros((n_leaves, 3))
    leaf_nor = np.zeros((n_leaves, 3))
    pet_s = np.zeros((n_leaves, 3))
    pet_e = np.zeros((n_leaves, 3))
    l0, l1 = float(petiole_length_limits[0]), float(petiole_length_limits[1])

    for i in range(n_leaves):
        if inc_mode == "rejection":
            while True:
                prop = rand() * math.pi / 2
                fv = f_inc(prop)
                vv = rand() * max_f_inc
                if vv < fv:
                    inc_l = prop
                    break
        elif inc_mode == "inverse":
            inc_l = F_inc_inv(rand())
        else:
            inc_l = p_inc[0]
        if az_mode == "rejection":
            while True:
                prop = rand() * 2 * math.pi
                fv = f_az(prop)
                vv = rand() * max_f_az
                if vv < fv:
                    az_l = prop
                    break
        else:
            az_l = p_az[0]
        nrm = np.array([math.sin(inc_l) * math.cos(az_l + math.pi / 2),
                        math.sin(inc_l) * math.sin(az_l + math.pi / 2),
                        math.cos(inc_l)])
        leaf_nor[i] = nrm
        phi = 2 * math.pi * rand()
        if 1e-3 < inc < (math.pi - 1e-3):
            side = cross(cyl_axis, (0.0, 0.0, 1.0))
            side = side / norm(side)
            up = cross(side, cyl_axis)
            up = up / norm(up)
            if up[2] < 0:
                up = -up
            psrd = rotation_matrix(cyl_axis, phi) @ up
        else:
            if cyl_axis[2] > 0:
                north = cross((-1.0, 0.0, 0.0), cyl_axis)
                north = north / norm(north)
                psrd = rotation_matrix(cyl_axis, phi) @ north
            else:
                north = cross((1.0, 0.0, 0.0), cyl_axis)
                north = north / norm(north)
                psrd = rotation_matrix(-cyl_axis, phi) @ north
        if norm(psrd - nrm) > 1e-3 and norm(psrd + nrm) > 1e-3:
            pside = cross(psrd, nrm)
        else:
            psrd = rotation_matrix(cyl_axis, math.pi / 6 - rand() * math.pi / 3) @ psrd
            pside = cross(psrd, nrm)
        pside = pside / norm(pside)
        pdir = cross(nrm, pside)
        pdir = pdir / norm(pdir)
        leaf_dir[i] = pdir
        pos = rand() * length
        pet_s[i] = pos * cyl_axis + radius * psrd
        plen = (l1 - l0) * rand() + l0
        pet_e[i] = pet_s[i] + plen * pdir
    return leaf_dir, leaf_nor, pet_s, pet_e


# -------------------------------------------------------------------- checks

def check_target_distributions(td: dict) -> None:
    """Checks of check_inputs_direct.m on the target distributions."""
    need = ["dTypeLADDh", "dTypeLADDd", "dTypeLADDc", "dTypeLODinc", "dTypeLODaz", "dTypeLSD",
            "pLADDh", "pLADDd", "pLADDc", "fun_pLODinc", "fun_pLODaz", "fun_pLSD"]
    for k in need:
        if k not in td:
            raise ValueError(f"TargetDistributions.{k} is missing.")
    xx = np.arange(0, 1.0005, 0.001)
    for key, pkey in (("dTypeLADDh", "pLADDh"), ("dTypeLADDd", "pLADDd")):
        t = td[key]
        p = np.asarray(td[pkey], dtype=float).ravel()
        if t not in LADD_HD_TYPES:
            raise ValueError(f"{key} not recognized.")
        if t == "polynomial" and np.any(np.polyval(p, xx) < 0):
            raise ValueError(f"{pkey} polynomial is negative on [0,1].")
        if t == "polynomialmixture":
            nP = (len(p) - 1) // 2
            w = p[-1]
            if w < 0 or w > 1:
                raise ValueError(f"{pkey} mixture weight not in [0,1].")
            if np.any(w * np.polyval(p[:nP], xx) + (1 - w) * np.polyval(p[nP:2 * nP], xx) < 0):
                raise ValueError(f"{pkey} polynomial is negative on [0,1].")
        if t in ("weibull", "beta") and np.any(p <= 0):
            raise ValueError(f"{pkey}: all parameters must be positive.")
        if t in ("weibullmixture", "betamixture"):
            if np.any(p[:4] <= 0):
                raise ValueError(f"{pkey}: all parameters must be positive.")
            if p[4] < 0 or p[4] > 1:
                raise ValueError(f"{pkey} mixture weight not in [0,1].")
    t = td["dTypeLADDc"]
    p = np.asarray(td["pLADDc"], dtype=float).ravel()
    if t not in LADD_C_TYPES:
        raise ValueError("dTypeLADDc not recognized.")
    if t == "vonmises" and p[1] <= 0:
        raise ValueError("pLADDc second parameter must be positive.")
    for k in ("fun_pLODinc", "fun_pLODaz", "fun_pLSD"):
        if not callable(td[k]):
            raise ValueError(f"TargetDistributions.{k} must be callable.")
    if td["dTypeLODinc"] not in LOD_INC_TYPES:
        raise ValueError("dTypeLODinc not recognized.")
    if td["dTypeLODaz"] not in LOD_AZ_TYPES:
        raise ValueError("dTypeLODaz not recognized.")
    if td["dTypeLSD"] not in LSD_TYPES:
        raise ValueError("dTypeLSD not recognized.")
