# This file is part of leafgen-py, an unofficial Python port of LeafGen
# (https://github.com/InverseTampere/leafgen, release v1.0.0).
# LeafGen: Mönkkönen, Van den Broeck, Ali-Löytty, Calders and Raumonen (2025).
#
# Port of: src/common-functions/preprocess_cylinders.m,
# src/common-functions/calculate_relative_distance_along_subbranch.m and
# src/common-functions/calculate_compass_direction.m
#
# leafgen-py is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. It is distributed WITHOUT ANY WARRANTY; see LICENSE.

"""Cylinder preprocessing and the structural variables of the LADD.

The ports keep the original's behaviour, including its quirks (for example
the relative position given to split cylinders, and the branch order field
of merged short cylinders); see NOTES in the README.
"""

from __future__ import annotations

import math

import numpy as np

FIELDS = ("relative_height", "relative_position", "branch_order", "axis", "length",
          "radius", "is_last", "start_point", "branch_index", "index_in_branch")


def preprocess_cylinders(cp: dict, length_limits, length_type: str):
    """Split long cylinders (and merge short ones) as in preprocess_cylinders.m.

    Returns (new_parameters, original_index) where original_index holds the
    1-based index of the source cylinder of every new cylinder.
    """
    lmin = float(length_limits[0])
    lmax = float(length_limits[-1])
    rh_us = np.asarray(cp["relative_height"], dtype=float)
    rp_us = np.asarray(cp["relative_position"], dtype=float)
    bo_us = np.asarray(cp["branch_order"], dtype=float)
    ax_us = np.asarray(cp["axis"], dtype=float)
    ln_us = np.asarray(cp["length"], dtype=float)
    rd_us = np.asarray(cp["radius"], dtype=float)
    il_us = np.asarray(cp["is_last"], dtype=bool)
    sp_us = np.asarray(cp["start_point"], dtype=float)
    bi_us = np.asarray(cp["branch_index"], dtype=np.int64)
    iib_us = np.asarray(cp["index_in_branch"], dtype=float)
    n0 = len(rh_us)

    rh = np.zeros(n0); rp = np.zeros(n0); bo = np.zeros(n0); ax = np.zeros((n0, 3))
    ln = np.zeros(n0); rd = np.zeros(n0); il = np.zeros(n0, dtype=bool)
    sp = np.zeros((n0, 3)); bi = np.zeros(n0, dtype=np.int64); iib = np.zeros(n0)
    og = np.zeros(n0, dtype=np.int64)
    k = 0
    for ib in range(1, int(bi_us.max()) + 1):
        ind = np.flatnonzero(bi_us == ib)
        if ind.size == 0:
            continue
        perm = np.argsort(iib_us[ind], kind="stable")
        sel = ind[perm]
        kk = k + len(sel)
        rh[k:kk] = rh_us[sel]; rp[k:kk] = rp_us[sel]; bo[k:kk] = bo_us[sel]
        ax[k:kk] = ax_us[sel]; ln[k:kk] = ln_us[sel]; rd[k:kk] = rd_us[sel]
        il[k:kk] = il_us[sel]; sp[k:kk] = sp_us[sel]; bi[k:kk] = bi_us[sel]
        iib[k:kk] = iib_us[sel]; og[k:kk] = sel + 1
        k = kk

    mid = sp + 0.5 * ln[:, None] * ax
    end = sp + ln[:, None] * ax
    allz = np.concatenate([sp[:, 2], mid[:, 2], end[:, 2]])
    max_h = allz.max()
    min_h = allz.min()
    n = len(ln)

    out = {f: [] for f in FIELDS}
    orig = []
    iib_counter = np.zeros(int(bi.max()) + 1)

    def push(rh_, rp_, bo_, ax_, ln_, rd_, il_, sp_, bi_, iib_, og_):
        out["relative_height"].append(rh_); out["relative_position"].append(rp_)
        out["branch_order"].append(bo_); out["axis"].append(np.asarray(ax_, dtype=float))
        out["length"].append(ln_); out["radius"].append(rd_); out["is_last"].append(bool(il_))
        out["start_point"].append(np.asarray(sp_, dtype=float)); out["branch_index"].append(int(bi_))
        out["index_in_branch"].append(iib_); orig.append(int(og_))

    absolute = length_type == "absolute"
    relative = length_type == "relative branch"
    n_skip = 0
    for i in range(n):
        if n_skip > 0:
            n_skip -= 1
            continue
        too_long = too_short = False
        if absolute:
            too_long = ln[i] > lmax
            too_short = ln[i] < lmin
        elif relative:
            cyl_rel = rp[i] if iib[i] == 1 else rp[i] - rp[i - 1]
            too_long = cyl_rel > lmax
            too_short = cyl_rel < lmin
        if too_long:
            kparts = int(math.ceil((ln[i] if absolute else cyl_rel) / lmax))
            new_len = ln[i] / kparts
            longer = False
            if absolute:
                longer = new_len > lmin
            elif relative:
                longer = cyl_rel / kparts > lmin
            if longer:
                for ii in range(1, kparts + 1):
                    sp_ = sp[i] + (ii - 1) * new_len * ax[i]
                    mp_ = sp_ + 0.5 * new_len * ax[i]
                    il_ = bool(il[i]) and ii == kparts
                    rh_ = (mp_[2] - min_h) / (max_h - min_h)
                    if i == 0 or bi[i] != bi[i - 1]:
                        rp_ = (ii / kparts) * rp[i]
                    else:
                        rp_ = (ii / kparts) * (rp[i] - rp[i - 1])
                    if rh_ > 1 or rh_ < 0:
                        raise ValueError("Invalid relative height for a cylinder")
                    push(rh_, rp_, bo[i], ax[i], new_len, rd[i], il_, sp_, bi[i],
                         iib[i] + (ii - 1) + iib_counter[bi[i]], og[i])
                iib_counter[bi[i]] += kparts - 1
            else:
                push(rh[i], rp[i], bo[i], ax[i], ln[i], rd[i], il[i], sp[i], bi[i],
                     iib[i] + iib_counter[bi[i]], og[i])
        elif too_short:
            bi_c = bi[i]
            comb = ln[i]
            bi_next = bi[i + 1] if i < n - 1 else -1
            ii = i
            if absolute:
                under = comb < lmin
            else:
                branch_len = ln[bi == bi_c].sum()
                under = comb / branch_len < lmin
            while under and bi_next == bi_c:
                ii += 1
                comb += ln[ii]
                if absolute:
                    under = comb < lmin
                # (the original tests the misspelt type "branch relative"
                # here, so in relative mode 'under' is not updated)
                if ii + 1 <= n - 1:
                    bi_next = bi[ii + 1]
                else:
                    break
            new_start = sp[i]
            new_end = sp[ii] + ln[ii] * ax[ii]
            new_axis = (new_end - new_start) / np.linalg.norm(new_end - new_start)
            new_mid = new_start + 0.5 * comb * new_axis
            push((new_mid[2] - min_h) / (max_h - min_h), rp[ii], bi_c, new_axis, comb,
                 rd[i:ii + 1].mean(), il[ii], sp[i], bi[i],
                 iib[i] + iib_counter[bi[i]], og[ii])
            iib_counter[bi_c] = i - ii
            n_skip = ii - i
        else:
            push(rh[i], rp[i], bo[i], ax[i], ln[i], rd[i], il[i], sp[i], bi[i],
                 iib[i] + iib_counter[bi[i]], og[i])

    new = {
        "relative_height": np.asarray(out["relative_height"], dtype=float),
        "relative_position": np.asarray(out["relative_position"], dtype=float),
        "branch_order": np.asarray(out["branch_order"], dtype=float),
        "axis": np.vstack(out["axis"]),
        "length": np.asarray(out["length"], dtype=float),
        "radius": np.asarray(out["radius"], dtype=float),
        "is_last": np.asarray(out["is_last"], dtype=bool),
        "start_point": np.vstack(out["start_point"]),
        "branch_index": np.asarray(out["branch_index"], dtype=np.int64),
        "index_in_branch": np.asarray(out["index_in_branch"], dtype=float),
    }
    return new, np.asarray(orig, dtype=np.int64)


def calculate_relative_distance_along_subbranch(cp: dict) -> np.ndarray:
    bi = np.asarray(cp["branch_index"])
    ln = np.asarray(cp["length"], dtype=float)
    out = np.zeros(len(bi))
    for ib in range(1, int(bi.max()) + 1):
        idx = np.flatnonzero(bi == ib)
        if idx.size == 0:
            continue
        cum = np.cumsum(ln[idx])
        out[idx] = cum / cum[-1]
    return out


def calculate_compass_direction(cp: dict) -> np.ndarray:
    sp = np.asarray(cp["start_point"], dtype=float)
    ax = np.asarray(cp["axis"], dtype=float)
    ax = ax / np.sqrt(np.sum(ax ** 2, axis=1))[:, None]
    ln = np.asarray(cp["length"], dtype=float)
    w = ln / ln.max()
    mid = sp + 0.5 * ln[:, None] * ax
    midh = np.column_stack([mid[:, 0], mid[:, 1], np.zeros(len(ln))])
    mean_pt = np.sum(w[:, None] * midh, axis=0) / w.sum()
    pos = midh - mean_pt
    zero = np.sum(pos, axis=1) == 0     # as in the original (sum, not norm)
    pos[:, 1] = pos[:, 1] + zero
    d = pos / np.sqrt(np.sum(pos ** 2, axis=1))[:, None]
    cd = np.arccos(np.clip(d @ np.array([0.0, 1.0, 0.0]), -1, 1))
    cd[d[:, 0] > 0] = 2 * np.pi - cd[d[:, 0] > 0]
    return cd
