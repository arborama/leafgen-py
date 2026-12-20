# This file is part of leafgen-py, an unofficial Python port of LeafGen
# (https://github.com/InverseTampere/leafgen, release v1.0.0).
# LeafGen: Mönkkönen, Van den Broeck, Ali-Löytty, Calders and Raumonen (2025).
#
# Port of: src/classes/@CubeVoxelization/CubeVoxelization.m
#
# leafgen-py is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. It is distributed WITHOUT ANY WARRANTY; see LICENSE.

"""Sparse cube voxelization used for neighbour queries.

The original stores a dense cell array; here a dict keyed by the (1-based)
cube coordinates holds the same sets of object indices. Cube coordinates keep
LeafGen's 1-based convention so that clamping at the borders is identical.
"""

from __future__ import annotations

import math

import numpy as np


class CubeVoxelization:
    def __init__(self, edge: float, minp, maxp):
        self.edge_length = float(edge)
        self.minimum_point = np.asarray(minp, dtype=float).reshape(3)
        maxp = np.asarray(maxp, dtype=float).reshape(3)
        self.size = np.ceil((maxp - self.minimum_point) / self.edge_length).astype(np.int64)
        self.maximum_point = self.minimum_point + self.size * self.edge_length
        self.table: dict[tuple[int, int, int], set[int]] = {}
        self.object_count = 0
        self._objects: set[int] = set()

    def get_coordinates(self, cen) -> tuple[int, int, int]:
        """1-based cube coordinates of a point, clamped into the grid."""
        out = []
        for d in range(3):
            c = math.floor((float(cen[d]) - self.minimum_point[d]) / self.edge_length) + 1
            c = max(c, 1)
            c = min(c, int(self.size[d]))
            out.append(c)
        return (out[0], out[1], out[2])

    def get_neighbor_objects(self, cc) -> list[int]:
        """Sorted unique objects in the 3 x 3 x 3 neighbourhood of ``cc``."""
        if self.object_count == 0:
            return []
        lims = []
        for d in range(3):
            lo = cc[d] - 1 if cc[d] != 1 else cc[d]
            hi = cc[d] + 1 if cc[d] != int(self.size[d]) else cc[d]
            lims.append((lo, hi))
        found: set[int] = set()
        tab = self.table
        for i in range(lims[0][0], lims[0][1] + 1):
            for j in range(lims[1][0], lims[1][1] + 1):
                for k in range(lims[2][0], lims[2][1] + 1):
                    s = tab.get((i, j, k))
                    if s:
                        found.update(s)
        return sorted(found)

    def add_object_by_cc(self, cc, index: int) -> None:
        """Add object ``index`` to one cube (cc is a 3-tuple) or many (n x 3)."""
        arr = np.asarray(cc)
        if arr.ndim == 1:
            arr = arr.reshape(1, 3)
        for row in arr:
            key = (int(row[0]), int(row[1]), int(row[2]))
            s = self.table.get(key)
            if s is None:
                self.table[key] = {int(index)}
            else:
                s.add(int(index))
        if int(index) not in self._objects:
            self._objects.add(int(index))
            self.object_count += 1
