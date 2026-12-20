# This file is part of leafgen-py, an unofficial Python port of LeafGen
# (https://github.com/InverseTampere/leafgen, release v1.0.0).
# LeafGen: Mönkkönen, Van den Broeck, Ali-Löytty, Calders and Raumonen (2025).
#
# Port of the parts of src/classes/@QSMBCylindrical (QSMBCylindrical.m,
# cylinder_triangle_intersect.m) and src/classes/@QSMB/QSMB.m that the QSM
# direct method uses: construction from a TreeQSM struct, "uncompress",
# get_block_properties, toVoxels and the cylinder-triangle intersection test.
#
# leafgen-py is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. It is distributed WITHOUT ANY WARRANTY; see LICENSE.

"""Cylinder QSM (TreeQSM layout) as used by LeafGen's QSM direct method.

Indices: the public arrays are 0-based numpy arrays, but ``parent`` keeps the
TreeQSM convention (1-based index of the parent cylinder, 0 for none) and
``branch_index`` / ``index_in_branch`` keep their 1-based values, so the
ported algorithms read the same as the original.
"""

from __future__ import annotations

import math
from typing import Iterable

import numpy as np

from .voxel import CubeVoxelization


class QSMBCylindrical:
    def __init__(self, start, axis, length, radius, parent, branch, added=None):
        # LeafGen stores the cylinder geometry in single precision
        # (set_datatypes); values are rounded to float32 here, then the
        # computations run in float64.
        f32 = lambda a: np.asarray(a, dtype=np.float32).astype(np.float64)  # noqa: E731
        self.cylinder_start_point = f32(start).reshape(-1, 3)
        self.cylinder_axis = f32(axis).reshape(-1, 3)
        self.cylinder_length = f32(length).reshape(-1)
        self.cylinder_radius = f32(radius).reshape(-1)
        self.cylinder_parent = np.asarray(parent, dtype=np.int64).reshape(-1)
        self.cylinder_branch_index = np.asarray(branch, dtype=np.int64).reshape(-1)
        n = self.cylinder_start_point.shape[0]
        self.block_count = n
        if added is None:
            self.cylinder_added = np.zeros(n, dtype=bool)
        else:
            self.cylinder_added = np.asarray(added).reshape(-1).astype(bool)
        self._uncompress()
        self._frames = None

    # ------------------------------------------------------------------ input
    @classmethod
    def from_struct(cls, qsm) -> "QSMBCylindrical":
        """From a TreeQSM-style mapping with a ``cylinder`` sub-mapping."""
        cyl = qsm["cylinder"]
        added = cyl["added"] if "added" in cyl else None
        return cls(cyl["start"], cyl["axis"], cyl["length"], cyl["radius"],
                   cyl["parent"], cyl["branch"], added)

    @classmethod
    def from_mat(cls, path, variable: str | None = None) -> "QSMBCylindrical":
        """Load a TreeQSM ``.mat`` file holding one QSM struct.

        LeafGen's demo uses ``importdata``, which returns the single variable
        stored in the file; ``variable`` picks one if there are several.
        """
        from scipy.io import loadmat

        m = loadmat(path, squeeze_me=False)
        keys = [k for k in m if not k.startswith("__")]
        if variable is None:
            if len(keys) != 1:
                raise ValueError(f"{path} holds {keys}; pass variable=")
            variable = keys[0]
        q = m[variable]
        while q.dtype.names is None and q.dtype == object:
            q = q.flat[0]
        c = q["cylinder"].flat[0]
        names = c.dtype.names
        get = lambda f: np.asarray(c[f].flat[0])  # noqa: E731
        added = get("added") if "added" in names else None
        return cls(get("start"), get("axis"), get("length"), get("radius"),
                   get("parent"), get("branch"), added)

    # ------------------------------------------------------------ uncompress
    def _uncompress(self) -> None:
        n = self.block_count
        par = self.cylinder_parent
        bi = self.cylinder_branch_index
        order = np.full(n, np.nan)
        iib = np.zeros(n)
        order[par == 0] = 0
        iib[par == 0] = 1
        for i in range(n):
            jpar = par[i]
            if jpar > 0:
                p = jpar - 1
                if not np.isnan(order[p]):
                    order[i] = order[p] if bi[i] == bi[p] else order[p] + 1
                if iib[p] > 0:
                    iib[i] = iib[p] + 1 if bi[i] == bi[p] else 1
        self.cylinder_branch_order = order
        self.cylinder_index_in_branch = iib
        sp = self.cylinder_start_point
        ax = self.cylinder_axis
        ln = self.cylinder_length
        self.cylinder_end_point = sp + ax * ln[:, None]
        self.cylinder_mid_point = sp + ax * (ln[:, None] / 2)
        is_last = np.zeros(n, dtype=bool)
        for b in np.unique(bi):
            ib = bi == b
            mx = np.max(iib[ib])
            is_last[ib & (iib == mx)] = True
        self.cylinder_is_last = is_last
        r = self.cylinder_radius[:, None]
        # As in the original, both "plus" and "minus" corner sets add the
        # radius, so the box is the end/start points shifted by +r.
        ep = self.cylinder_end_point + r
        spr = sp + r
        allp = np.vstack([ep, ep, spr, spr])
        self.tree_limits = np.vstack([allp.min(axis=0), allp.max(axis=0)])

    # ------------------------------------------------------------ properties
    def get_block_properties(self, labels: Iterable[str]) -> dict:
        props: dict = {}
        for lab in labels:
            lab = lab.lower()
            if lab in ("start_point", "axis", "length", "radius", "parent",
                       "branch_index", "branch_order", "index_in_branch", "is_last"):
                props[lab] = getattr(self, "cylinder_" + lab).copy()
            elif lab == "relative_height":
                mean_h = 0.5 * (self.cylinder_start_point[:, 2] + self.cylinder_end_point[:, 2])
                tl = self.tree_limits
                props[lab] = (mean_h - tl[0, 2]) / (tl[1, 2] - tl[0, 2])
            elif lab == "relative_position":
                bi = self.cylinder_branch_index
                iib = self.cylinder_index_in_branch
                ln = self.cylinder_length
                rp = np.zeros(self.block_count)
                for i in range(1, int(bi.max()) + 1):
                    jb = np.flatnonzero(bi == i)
                    if jb.size == 0:
                        continue
                    jc = np.argsort(iib[jb], kind="stable")
                    cum = np.cumsum(ln[jb[jc]])
                    # Assigned in the branch's stored order, as in the original.
                    rp[jb] = cum / cum[-1]
                props[lab] = rp
            else:
                raise KeyError(lab)
        return props

    # ----------------------------------------------------------- voxelization
    @staticmethod
    def _voxel_samples(edge, sp, ax, h, r) -> np.ndarray:
        point_dist = edge / 2
        n_ring = int(math.ceil(r / point_dist))
        ring_radius = np.linspace(0, 1, n_ring + 1)[1:]
        n_layer = int(math.ceil(h / point_dist)) + 1
        z = np.linspace(0, h, n_layer)
        pts = []
        for ri in ring_radius:
            x = point_dist / (2 * r * ri)
            if x > 1:
                # asin of an argument above 1 is complex in MATLAB/Octave;
                # max(ceil(pi/asin(x)), 3) then resolves to 3 (the complex
                # value has modulus below 3).
                nv = 3
            else:
                nv = max(int(math.ceil(math.pi / math.asin(x))), 3)
            ang = np.linspace(0, 2 * np.pi, nv + 1)[:-1]
            xx = np.cos(ang) * ri * r
            yy = np.sin(ang) * ri * r
            X = np.tile(xx, (n_layer, 1))
            Y = np.tile(yy, (n_layer, 1))
            Z = np.tile(z[:, None], (1, nv))
            pts.append(np.column_stack([X.ravel(order="F"), Y.ravel(order="F"), Z.ravel(order="F")]))
        pts.append(np.column_stack([np.zeros(n_layer), np.zeros(n_layer), z]))
        P = np.vstack(pts)
        if ax[2] == 1:
            R = np.eye(3)
        elif ax[2] == -1:
            R = np.array([[-1.0, 0, 0], [0, 1, 0], [0, 0, -1]])
        else:
            axx = np.cross(ax, [0.0, 0.0, 1.0])
            axx = axx / np.linalg.norm(axx)
            axy = np.cross(axx, ax)
            R = np.vstack([axx, axy, ax])
        return P @ R + sp

    def to_voxels(self, edge, minp, maxp) -> CubeVoxelization:
        vox = CubeVoxelization(edge, minp, maxp)
        minp = np.asarray(minp, dtype=float)
        for i in range(self.block_count):
            P = self._voxel_samples(edge, self.cylinder_start_point[i], self.cylinder_axis[i],
                                    self.cylinder_length[i], self.cylinder_radius[i])
            cc = np.floor((P - minp) / edge).astype(np.int64) + 1
            cc = np.unique(cc, axis=0)
            cc = np.minimum(cc, vox.size)
            cc = np.maximum(cc, 1)
            vox.add_object_by_cc(cc, i)
        return vox

    # ----------------------------------------------------------- intersection
    def _ensure_frames(self) -> None:
        if self._frames is not None:
            return
        n = self.block_count
        E = np.zeros((n, 3, 3))
        e3 = np.array([0.0, 0.0, 1.0])
        for j in range(n):
            D = self.cylinder_axis[j]
            if np.all(D == e3):
                U = np.array([1.0, 0, 0])
                V = np.array([0.0, 1, 0])
            else:
                U = np.cross(D, e3)
                U = U / np.linalg.norm(U)
                V = np.cross(D, U)
            E[j] = np.vstack([U, V, D])
        self._frames = E

    def block_triangle_intersection(self, blocks, tris) -> bool:
        """True if any of the cylinders ``blocks`` (0-based) meets any triangle.

        ``tris`` is (n_tri x 9): the three vertices of each triangle in a row.
        A cheap exact pre-filter drops cylinder-triangle pairs that cannot
        meet (all vertices beyond one end cap, or all beyond one side of the
        bounding square of the cross-section); the remaining pairs go through
        the ported case analysis, so the result equals the original's.
        """
        if len(blocks) == 0:
            return False
        self._ensure_frames()
        blocks = np.asarray(blocks, dtype=np.int64)
        E = self._frames[blocks]                     # (m,3,3)
        C = self.cylinder_mid_point[blocks]          # (m,3)
        h2 = self.cylinder_length[blocks] / 2
        r = self.cylinder_radius[blocks]
        tris = np.asarray(tris, dtype=float).reshape(-1, 9)
        for t in range(tris.shape[0]):
            P = tris[t].reshape(3, 3)                # rows = vertices
            PC = P[None, :, :] - C[:, None, :]       # (m,3,3)
            Q = np.einsum("mvk,mjk->mvj", PC, E)     # (m,3 vertices,3 coords)
            z = Q[:, :, 2]
            x = Q[:, :, 0]
            y = Q[:, :, 1]
            keep = ~((z.max(axis=1) < -h2) | (z.min(axis=1) > h2))
            keep &= ~((x.min(axis=1) > r) | (x.max(axis=1) < -r)
                      | (y.min(axis=1) > r) | (y.max(axis=1) < -r))
            for m in np.flatnonzero(keep):
                if _cylinder_triangle_intersect_local(Q[m], 2 * h2[m], r[m], False):
                    return True
        return False


def _cylinder_triangle_intersect_local(Q, h, r, edgehit) -> bool:
    """Case analysis of cylinder_triangle_intersect.m on local coordinates.

    ``Q`` holds the triangle vertices (rows) in the cylinder frame centred at
    the cylinder mid point.
    """
    h2 = h / 2
    order = np.argsort(Q[:, 2], kind="stable")
    Q = Q[order]
    x = Q[:, 0]
    y = Q[:, 1]
    z = Q[:, 2]
    if z[2] < -h2 or z[0] > h2:
        return False
    if z[0] >= -h2 and z[2] <= h2:
        return _polygon_check(Q[:, :2], r, edgehit)
    Q1 = Q[0, :2]
    Q2 = Q[1, :2]
    Q3 = Q[2, :2]
    if z[0] < -h2:
        if z[2] > h2:
            if z[1] >= h2:
                dlow = -h2 - z[0]
                dupp = h2 - z[0]
                z21 = z[1] - z[0]
                z31 = z[2] - z[0]
                p = np.vstack([Q1 + dlow / z31 * (Q3 - Q1), Q1 + dlow / z21 * (Q2 - Q1),
                               Q1 + dupp / z21 * (Q2 - Q1), Q1 + dupp / z31 * (Q3 - Q1)])
                return _polygon_check(p, r, edgehit)
            elif z[1] <= -h2:
                dlow = z[2] + h2
                dupp = z[2] - h2
                z32 = z[2] - z[1]
                z31 = z[2] - z[0]
                p = np.vstack([Q3 + dlow / z31 * (Q1 - Q3), Q3 + dlow / z32 * (Q2 - Q3),
                               Q3 + dupp / z32 * (Q2 - Q3), Q3 + dupp / z31 * (Q1 - Q3)])
                return _polygon_check(p, r, edgehit)
            else:
                dlow = -h2 - z[0]
                dupp = z[2] - h2
                z21 = z[1] - z[0]
                z31 = z[2] - z[0]
                z23 = z[2] - z[1]
                p = np.vstack([Q1 + dlow / z31 * (Q3 - Q1), Q1 + dlow / z21 * (Q2 - Q1), Q2,
                               Q3 + dupp / z23 * (Q2 - Q3), Q3 + dupp / z31 * (Q1 - Q3)])
                return _polygon_check(p, r, edgehit)
        elif z[2] > -h2:
            if z[1] <= -h2:
                dlow = z[2] + h / 2
                z32 = z[2] - z[1]
                z31 = z[2] - z[0]
                p = np.vstack([Q3 + dlow / z32 * (Q2 - Q3), Q3 + dlow / z31 * (Q1 - Q3), Q3])
                return _polygon_check(p, r, edgehit)
            else:
                dlow = -h2 - z[0]
                z31 = z[2] - z[0]
                z21 = z[1] - z[0]
                p = np.vstack([Q1 + dlow / z31 * (Q3 - Q1), Q1 + dlow / z21 * (Q2 - Q1), Q2, Q3])
                return _polygon_check(p, r, edgehit)
        else:
            if z[1] < -h2:
                if edgehit:
                    return bool(x[2] ** 2 + y[2] ** 2 <= r)
                return False
            else:
                if edgehit:
                    return _line_segment_check(Q2, Q3, r, edgehit)
                return False
    elif z[0] < h2:
        if z[1] >= h2:
            dupp = h2 - z[0]
            z31 = z[2] - z[0]
            z21 = z[1] - z[0]
            p = np.vstack([Q1 + dupp / z31 * (Q3 - Q1), Q1 + dupp / z21 * (Q2 - Q1), Q1])
            return _polygon_check(p, r, edgehit)
        else:
            dupp = h2 - z[2]
            z23 = z[1] - z[2]
            z13 = z[0] - z[2]
            p = np.vstack([Q3 + dupp / z23 * (Q2 - Q3), Q3 + dupp / z13 * (Q1 - Q3), Q1, Q2])
            return _polygon_check(p, r, edgehit)
    else:
        if z[1] > h2:
            if edgehit:
                return bool(x[0] ** 2 + y[0] ** 2 <= r)
            return False
        else:
            if edgehit:
                return _line_segment_check(Q2, Q1, r, edgehit)
            return False


def _polyarea(p) -> float:
    x = p[:, 0]
    y = p[:, 1]
    return abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))) / 2


def _inpolygon_origin(p) -> bool:
    """inpolygon(0, 0, px, py): inside or on the boundary."""
    n = p.shape[0]
    inside = False
    for i in range(n):
        ax, ay = p[i]
        bx, by = p[(i + 1) % n]
        # on the edge?
        crs = ax * by - ay * bx
        if crs == 0 and min(ax, bx) <= 0 <= max(ax, bx) and min(ay, by) <= 0 <= max(ay, by):
            return True
        if (ay > 0) != (by > 0):
            xint = ax + (0 - ay) * (bx - ax) / (by - ay)
            if xint > 0:
                inside = not inside
    return inside


def _polygon_check(p, r, edgehit=False) -> bool:
    if _polyarea(p) > 0 and _inpolygon_origin(p):
        return True
    n = p.shape[0]
    for i in range(n):
        a = p[i]
        b = p[i + 1] if i < n - 1 else p[0]
        if _line_segment_check(a, b, r, edgehit):
            return True
    return False


def _line_segment_check(a, b, r, edgehit=False) -> bool:
    ab = a - b
    da = float(a[0] * ab[0] + a[1] * ab[1])
    if da <= 0:
        d = math.hypot(a[0], a[1])
    elif da >= float(ab[0] * ab[0] + ab[1] * ab[1]):
        d = math.hypot(b[0], b[1])
    else:
        n = -ab[1] * a[0] + ab[0] * a[1]
        d = abs(n) / math.hypot(ab[0], ab[1])
    return bool(d <= r) if edgehit else bool(d < r)
