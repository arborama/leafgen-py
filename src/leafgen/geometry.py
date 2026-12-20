# This file is part of leafgen-py, an unofficial Python port of LeafGen
# (https://github.com/InverseTampere/leafgen, release v1.0.0).
# LeafGen: Mönkkönen, Van den Broeck, Ali-Löytty, Calders and Raumonen (2025).
#
# Port of: src/common-functions/rotation_matrix.m and the small vector
# helpers used across LeafGen.
#
# leafgen-py is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. It is distributed WITHOUT ANY WARRANTY; see LICENSE.

"""Rotation matrix and 3-vector helpers."""

from __future__ import annotations

import math

import numpy as np


def rotation_matrix(u, k: float) -> np.ndarray:
    """Rotation by angle ``k`` about the (unit) axis ``u``.

    Same formula as LeafGen's ``rotation_matrix.m``; ``u`` is not normalised
    here, exactly as in the original.
    """
    u0, u1, u2 = float(u[0]), float(u[1]), float(u[2])
    c = math.cos(k)
    s = math.sin(k)
    return np.array(
        [
            [u0 * u0 + (1 - u0 * u0) * c, u0 * u1 * (1 - c) - u2 * s, u0 * u2 * (1 - c) + u1 * s],
            [u0 * u1 * (1 - c) + u2 * s, u1 * u1 + (1 - u1 * u1) * c, u1 * u2 * (1 - c) - u0 * s],
            [u0 * u2 * (1 - c) - u1 * s, u1 * u2 * (1 - c) + u0 * s, u2 * u2 + (1 - u2 * u2) * c],
        ]
    )


def cross(a, b) -> np.ndarray:
    """Cross product of two 3-vectors (plain floats, faster than np.cross)."""
    return np.array(
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    )


def norm(a) -> float:
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def safe_acos(x: float) -> float:
    """acos with the argument clipped to [-1, 1].

    MATLAB would return a complex number for |x| slightly above 1 (rounding);
    such values only occur through rounding, so clipping is the real-valued
    equivalent.
    """
    return math.acos(min(1.0, max(-1.0, x)))
