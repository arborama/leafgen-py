# This file is part of leafgen-py, an unofficial Python port of LeafGen
# (https://github.com/InverseTampere/leafgen, release v1.0.0).
# LeafGen: Mönkkönen, Van den Broeck, Ali-Löytty, Calders and Raumonen (2025).
#
# Port of: src/classes/@LeafModelTriangle/LeafModelTriangle.m and
# src/classes/@LeafModel/LeafModel.m (the parts used by the QSM direct
# method, plus geometry output and OBJ export).
#
# leafgen-py is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. It is distributed WITHOUT ANY WARRANTY; see LICENSE.

"""Triangle-mesh leaves: placement, intersection test and geometry."""

from __future__ import annotations

import numpy as np

EPS = np.finfo(float).eps


class LeafModelTriangle:
    def __init__(self, vertices, triangles):
        """``vertices``: (n x 3) leaf base geometry; ``triangles``: (m x 3),
        1-based vertex indices as in LeafGen."""
        self.base_vertices = np.asarray(vertices, dtype=float).reshape(-1, 3)
        self.base_triangles = np.asarray(triangles, dtype=np.int64).reshape(-1, 3)
        self.triangle_count = self.base_triangles.shape[0]
        self.base_dimensions = self.base_vertices.max(axis=0) - self.base_vertices.min(axis=0)
        t0 = self.base_triangles - 1
        v1 = self.base_vertices[t0[:, 1]] - self.base_vertices[t0[:, 0]]
        v2 = self.base_vertices[t0[:, 2]] - self.base_vertices[t0[:, 0]]
        A = np.cross(v1, v2)
        self.base_area = float(np.sum(np.sqrt(np.sum(A ** 2, axis=1))) / 2)
        self.leaf_count = 0
        self.leaf_area = 0.0
        self._start: list = []
        self._dir: list = []
        self._normal: list = []
        self._scale: list = []
        self._parent: list = []
        self._petiole: list = []
        # per leaf: triangle vertices (ntri x 9), unit normals (ntri x 3), plane offsets (ntri)
        cap = 1024
        self._tri_v = np.empty((cap, self.triangle_count, 9))
        self._tri_n = np.empty((cap, self.triangle_count, 3))
        self._tri_z = np.empty((cap, self.triangle_count))

    # --------------------------------------------------------------- arrays
    @property
    def leaf_start_point(self) -> np.ndarray:
        return np.asarray(self._start, dtype=float).reshape(-1, 3)

    @property
    def leaf_direction(self) -> np.ndarray:
        return np.asarray(self._dir, dtype=float).reshape(-1, 3)

    @property
    def leaf_normal(self) -> np.ndarray:
        return np.asarray(self._normal, dtype=float).reshape(-1, 3)

    @property
    def leaf_scale(self) -> np.ndarray:
        return np.asarray(self._scale, dtype=float).reshape(-1, 3)

    @property
    def leaf_parent(self) -> np.ndarray:
        return np.asarray(self._parent, dtype=np.int64).reshape(-1)

    @property
    def petiole_start_point(self) -> np.ndarray:
        return np.asarray(self._petiole, dtype=float).reshape(-1, 3)

    # ------------------------------------------------------------- geometry
    def triangles(self, origin, direction, normal, scale) -> np.ndarray:
        """Triangles of one leaf as an (ntri x 9) array (vertex rows joined)."""
        V = self._vertices(origin, direction, normal, scale)
        t0 = self.base_triangles - 1
        return np.hstack([V[t0[:, 0]], V[t0[:, 1]], V[t0[:, 2]]])

    def _vertices(self, origin, direction, normal, scale) -> np.ndarray:
        E = np.vstack([np.cross(normal, direction), direction, normal])
        return (self.base_vertices * np.asarray(scale)) @ E + np.asarray(origin)

    def compute_geometry(self):
        """All leaves as (vertices, faces); faces are 1-based like LeafGen's."""
        n = self.leaf_count
        nb = self.base_vertices.shape[0]
        if n == 0:
            return np.zeros((0, 3)), np.zeros((0, 3), dtype=np.int64)
        S = self.leaf_start_point
        D = self.leaf_direction
        N = self.leaf_normal
        SC = self.leaf_scale
        X = np.cross(N, D)
        bv = self.base_vertices
        # vert = (base .* scale) * [x; dir; normal] + origin, for every leaf
        V = (bv[None, :, 0:1] * SC[:, None, 0:1]) * X[:, None, :] \
            + (bv[None, :, 1:2] * SC[:, None, 1:2]) * D[:, None, :] \
            + (bv[None, :, 2:3] * SC[:, None, 2:3]) * N[:, None, :] \
            + S[:, None, :]
        V = V.reshape(n * nb, 3)
        F = (np.repeat(np.arange(n), self.triangle_count)[:, None] * nb
             + np.tile(self.base_triangles, (n, 1)))
        return V, F

    # ------------------------------------------------------------ add leaf
    def add_leaf(self, origin, direction, normal, scale, parent, petiole, tris=None):
        if tris is None:
            tris = self.triangles(origin, direction, normal, scale)
        index = self.leaf_count
        if index >= self._tri_v.shape[0]:
            grow = self._tri_v.shape[0]
            self._tri_v = np.concatenate([self._tri_v, np.empty((grow,) + self._tri_v.shape[1:])])
            self._tri_n = np.concatenate([self._tri_n, np.empty((grow,) + self._tri_n.shape[1:])])
            self._tri_z = np.concatenate([self._tri_z, np.empty((grow,) + self._tri_z.shape[1:])])
        vec1 = tris[:, 3:6] - tris[:, 0:3]
        vec2 = tris[:, 6:9] - tris[:, 0:3]
        tn = np.cross(vec1, vec2)
        tn = tn / np.sqrt(np.sum(tn ** 2, axis=1))[:, None]
        self._tri_v[index] = tris
        self._tri_n[index] = tn
        self._tri_z[index] = np.sum(tn * tris[:, 0:3], axis=1)
        self._start.append(np.asarray(origin, dtype=float))
        self._dir.append(np.asarray(direction, dtype=float))
        self._normal.append(np.asarray(normal, dtype=float))
        self._scale.append(np.asarray(scale, dtype=float))
        self._parent.append(int(parent))
        self._petiole.append(np.asarray(petiole, dtype=float))
        self.leaf_count = index + 1
        area = self.base_area * (float(scale[1]) ** 2)
        self.leaf_area += area
        return index, area

    # ---------------------------------------------------------- intersection
    def leaf_intersect(self, candidates, new_tris) -> bool:
        """True if the new leaf's triangles cross any candidate leaf.

        Vectorised form of LeafGen's loop: for every (candidate triangle, new
        triangle) pair the same two plane-side tests are applied, then the
        same six edge-triangle tests. The original returns on the first hit;
        the boolean result is the same.
        """
        if len(candidates) == 0:
            return False
        c = np.asarray(candidates, dtype=np.int64)
        nt = self.triangle_count
        CT = self._tri_v[c].reshape(-1, 9)       # (nc*nt, 9) candidate triangles
        CN = self._tri_n[c].reshape(-1, 3)
        CZ = self._tri_z[c].reshape(-1)
        NT = np.asarray(new_tris, dtype=float).reshape(nt, 9)
        # pairs: every candidate triangle with every new triangle
        a = np.repeat(np.arange(CT.shape[0]), nt)
        b = np.tile(np.arange(nt), CT.shape[0])
        NTv = NT.reshape(nt, 3, 3)               # (nt, vertex, xyz)
        # test 1: new triangle vertices on both sides of candidate plane
        tz = np.einsum("pk,pvk->pv", CN[a], NTv[b]) - CZ[a][:, None]
        straddle1 = ~(np.all(tz < 0, axis=1) | np.all(tz >= 0, axis=1))
        if not straddle1.any():
            return False
        a = a[straddle1]
        b = b[straddle1]
        # new triangle normal as in the original: cross(v3 - v1, v2 - v1)
        nn = np.cross(NT[:, 6:9] - NT[:, 0:3], NT[:, 3:6] - NT[:, 0:3])
        nn = nn / np.linalg.norm(nn, axis=1)[:, None]
        nz = np.sum(nn * NT[:, 0:3], axis=1)
        CTv = CT.reshape(-1, 3, 3)
        cz = np.einsum("pk,pvk->pv", nn[b], CTv[a]) - nz[b][:, None]
        straddle2 = ~(np.all(cz < 0, axis=1) | np.all(cz >= 0, axis=1))
        if not straddle2.any():
            return False
        a = a[straddle2]
        b = b[straddle2]
        newv = NTv[b]                            # (p,3,3)
        candv = CTv[a]
        for e0, e1 in ((0, 1), (1, 2), (2, 0)):
            if _seg_tri_any(newv[:, e0], newv[:, e1], candv):
                return True
        for e0, e1 in ((0, 1), (1, 2), (2, 0)):
            if _seg_tri_any(candv[:, e0], candv[:, e1], newv):
                return True
        return False


def _seg_tri_any(origin, end, tri) -> bool:
    """Vectorised LineSegTriIntersect over rows; True if any row hits."""
    d = end - origin
    d = d / np.linalg.norm(d, axis=1)[:, None]
    dist_lim = np.sum(d * (end - origin), axis=1)
    p1 = tri[:, 0]
    vec1 = tri[:, 1] - p1
    vec2 = tri[:, 2] - p1
    cross1 = np.cross(d, vec2)
    proj1 = np.sum(vec1 * cross1, axis=1)
    ok = np.abs(proj1) >= EPS
    if not ok.any():
        return False
    with np.errstate(divide="ignore", invalid="ignore"):
        op1 = origin - p1
        cross2 = np.cross(op1, vec1)
        u = np.sum(op1 * cross1, axis=1) / proj1
        v = np.sum(d * cross2, axis=1) / proj1
        dist = np.sum(vec2 * cross2, axis=1) / proj1
    hit = ok & ~((u < 0) | (v < 0) | (u + v > 1)) & (dist > 0) & (dist < dist_lim)
    return bool(hit.any())
