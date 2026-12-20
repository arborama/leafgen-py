# This file is part of leafgen-py, an unofficial Python port of LeafGen
# (https://github.com/InverseTampere/leafgen, release v1.0.0).
# LeafGen: Mönkkönen, Van den Broeck, Ali-Löytty, Calders and Raumonen (2025).
#
# Port of the OBJ branch of LeafModelTriangle.export_geometry /
# export_vert_face_obj.
#
# leafgen-py is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. It is distributed WITHOUT ANY WARRANTY; see LICENSE.

"""Leaf geometry output."""

from __future__ import annotations

import numpy as np


def export_leaves_obj(leaves, path, precision: int = 5) -> None:
    """Write all leaves as triangles to a Wavefront OBJ file ('%.<p>g')."""
    V, F = leaves.compute_geometry()
    fmt = f"%.{int(precision)}g"
    with open(path, "w") as fh:
        np.savetxt(fh, V, fmt=f"v {fmt} {fmt} {fmt}")
        np.savetxt(fh, F, fmt="f %d %d %d")


def leaves_to_arrays(leaves) -> dict:
    """The leaf parameters and geometry as plain numpy arrays."""
    V, F = leaves.compute_geometry()
    return {
        "leaf_start_point": leaves.leaf_start_point,
        "leaf_direction": leaves.leaf_direction,
        "leaf_normal": leaves.leaf_normal,
        "leaf_scale": leaves.leaf_scale,
        "leaf_parent": leaves.leaf_parent,
        "petiole_start_point": leaves.petiole_start_point,
        "leaf_area_total": leaves.leaf_area,
        "leaf_count": leaves.leaf_count,
        "base_area": leaves.base_area,
        "vertices": V,
        "faces": F,
    }
