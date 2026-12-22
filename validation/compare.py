# SPDX-License-Identifier: GPL-3.0-or-later
"""Validation test of leafgen-py against LeafGen's own output.

Implements the test in the Arborama calibration pre-registration
(github.com/arborama/arborama, docs/calibration/PREREGISTRATION.md,
"LeafGen port and its validation"):

* total leaf area of every port run within 1% of the set total;
* for each leaf-area-weighted distribution (leaf centre height relative to
  tree height; horizontal distance of the leaf centre from the stem axis,
  relative to crown radius; leaf normal inclination; leaf normal azimuth;
  single-leaf area), the two-sample Kolmogorov-Smirnov statistic between the
  pooled port leaves and the pooled reference leaves is no larger than the
  95th percentile of the statistics between pairs of single reference runs;
* for each distribution with a target set by the user, the statistic between
  the port's realised leaves and the target is no larger than the largest
  such statistic among the reference runs;
* the mean leaf count of the port runs lies within the range of the
  reference runs;
* the median correlation of leaf area per 0.5 m voxel between single port
  runs and single reference runs (all cross pairs) is at least the 5th
  percentile of the correlations between pairs of single reference runs;
* no port run has more intersecting leaf pairs than the most in any
  reference run.

Usage:
  python -I validation/compare.py --qsm ExampleQSM.mat --targets demo \
      --total-area 50 --ref 'ref/*.mat' --port 'port/*.npz' --out result.json
"""

from __future__ import annotations

import argparse
import glob
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.spatial import cKDTree
from scipy.special import betainc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from leafgen.qsm import QSMBCylindrical  # noqa: E402

DIST_NAMES = ("rel_height", "rel_stem_distance", "inclination", "azimuth", "leaf_area")
VOXEL = 0.5


# ------------------------------------------------------------------ loading
def load_run(path: str) -> dict:
    if path.endswith(".npz"):
        d = dict(np.load(path, allow_pickle=False))
    else:
        m = loadmat(path, squeeze_me=True)
        d = {k: m[k] for k in m if not k.startswith("__")}
    out = {
        "normal": np.asarray(d["leaf_normal"], dtype=float).reshape(-1, 3),
        "scale": np.asarray(d["leaf_scale"], dtype=float).reshape(-1, 3),
        "vertices": np.asarray(d["vertices"], dtype=float).reshape(-1, 3),
        "faces": np.asarray(d["faces"], dtype=np.int64).reshape(-1, 3),
        "base_area": float(np.asarray(d["base_area"])),
        "leaf_area_total": float(np.asarray(d["leaf_area_total"])),
        "leaf_count": int(np.asarray(d["leaf_count"])),
        "seed": int(np.asarray(d["seed"])),
        "oversampling_factor": float(np.asarray(d.get("oversampling_factor", 2)).item()),
        "requested_area": float(np.asarray(d["requested_area"]).item()) if "requested_area" in d else None,
        "path": path,
    }
    return out


# --------------------------------------------------------------- tree frame
class TreeFrame:
    """Tree height and stem axis from the QSM (identical for port and reference)."""

    def __init__(self, qsm: QSMBCylindrical):
        sp = qsm.cylinder_start_point
        ep = qsm.cylinder_end_point
        self.z0 = float(min(sp[:, 2].min(), ep[:, 2].min()))
        self.z1 = float(max(sp[:, 2].max(), ep[:, 2].max()))
        stem = np.flatnonzero(qsm.cylinder_branch_index == 1)
        stem = stem[np.argsort(qsm.cylinder_index_in_branch[stem], kind="stable")]
        pts = np.vstack([sp[stem], ep[stem[-1]][None, :]])
        self.stem_pts = pts
        # crown radius: largest horizontal distance of any cylinder end point
        # from the stem axis (a per-tree constant; the KS statistics do not
        # depend on it, since they are invariant to a common monotone map)
        allp = np.vstack([sp, ep])
        self.crown_radius = float(self.stem_distance(allp).max())

    def stem_xy_at(self, z):
        pts = self.stem_pts
        order = np.argsort(pts[:, 2], kind="stable")
        zz = pts[order, 2]
        x = np.interp(z, zz, pts[order, 0])
        y = np.interp(z, zz, pts[order, 1])
        return x, y

    def stem_distance(self, p):
        x, y = self.stem_xy_at(p[:, 2])
        return np.hypot(p[:, 0] - x, p[:, 1] - y)


# ------------------------------------------------------------- leaf values
def leaf_values(run: dict, frame: TreeFrame) -> dict:
    V = run["vertices"]
    F = run["faces"] - 1
    n = run["leaf_count"]
    tpl = F.shape[0] // n
    a = V[F[:, 0]]
    b = V[F[:, 1]]
    c = V[F[:, 2]]
    tri_area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    tri_cen = (a + b + c) / 3
    ta = tri_area.reshape(n, tpl)
    cen = (tri_cen.reshape(n, tpl, 3) * ta[:, :, None]).sum(axis=1) / ta.sum(axis=1)[:, None]
    area = run["base_area"] * run["scale"][:, 1] ** 2
    nrm = run["normal"] / np.linalg.norm(run["normal"], axis=1)[:, None]
    inc = np.arccos(np.clip(nrm[:, 2], -1, 1))
    az = np.mod(np.arctan2(-nrm[:, 0], nrm[:, 1]), 2 * np.pi)
    return {
        "centre": cen,
        "weights": area,
        "rel_height": (cen[:, 2] - frame.z0) / (frame.z1 - frame.z0),
        "rel_stem_distance": frame.stem_distance(cen) / frame.crown_radius,
        "inclination": inc,
        "azimuth": az,
        "leaf_area": area,
        "tri": np.stack([a, b, c], axis=1).reshape(n, tpl, 3, 3),
    }


# ------------------------------------------------------------- statistics
def wecdf_at(x, w, at):
    o = np.argsort(x, kind="stable")
    xs = x[o]
    cw = np.cumsum(w[o]) / w.sum()
    idx = np.searchsorted(xs, at, side="right")
    out = np.zeros(len(at))
    m = idx > 0
    out[m] = cw[idx[m] - 1]
    return out


def ks_weighted(x1, w1, x2, w2) -> float:
    at = np.unique(np.concatenate([x1, x2]))
    return float(np.max(np.abs(wecdf_at(x1, w1, at) - wecdf_at(x2, w2, at))))


def ks_target(x, w, cdf) -> float:
    o = np.argsort(x, kind="stable")
    xs = x[o]
    cw = np.cumsum(w[o]) / w.sum()
    cw_before = np.concatenate([[0.0], cw[:-1]])
    F = cdf(xs)
    return float(max(np.max(np.abs(cw - F)), np.max(np.abs(cw_before - F))))


def numeric_cdf(density, lo, hi, n=200001):
    xx = np.linspace(lo, hi, n)
    yy = density(xx)
    yy = np.where(np.isfinite(yy), yy, 0.0)
    c = np.concatenate([[0.0], np.cumsum(0.5 * (yy[1:] + yy[:-1]) * np.diff(xx))])
    c = c / c[-1]
    return lambda x: np.interp(x, xx, c)


def target_cdfs(name: str, frame: TreeFrame) -> dict:
    """User-set targets, written on the compared (area-weighted) variables."""
    out = {}
    if name == "demo":
        # LADD relative height: beta(22, 3) on relative height
        out["rel_height"] = lambda x: betainc(22, 3, np.clip(x, 0, 1))
        # LOD inclination: de Wit (a = 1, b = 2) on [0, pi/2]
        a, b = 1.0, 2.0
        dewit = lambda x: (1 + a * np.cos(b * x)) / (np.pi / 2 + (a / b) * np.sin(b * np.pi / 2))  # noqa: E731
        out["inclination"] = numeric_cdf(dewit, 0, np.pi / 2)
        # LOD azimuth: uniform on [0, 2 pi)
        out["azimuth"] = lambda x: np.clip(x / (2 * np.pi), 0, 1)
        # LSD: normal(0.004, 0.00025^2), negative values resampled; written
        # area-weighted (density proportional to a * f(a)) to match the
        # area-weighted realised distribution
        mu, sd = 0.004, 0.00025
        dens = lambda x: np.where(x > 0, x * np.exp(-0.5 * ((x - mu) / sd) ** 2), 0.0)  # noqa: E731
        out["leaf_area"] = numeric_cdf(dens, 0, mu + 12 * sd)
    elif name == "f1":
        out = target_cdfs("demo", frame)
        out["inclination"] = lambda x: 1 - np.cos(np.clip(x, 0, np.pi / 2))
    else:
        raise ValueError(name)
    return out


def voxel_areas(v: dict) -> dict:
    key = np.floor(v["centre"] / VOXEL).astype(np.int64)
    uniq, inv = np.unique(key, axis=0, return_inverse=True)
    s = np.bincount(inv.ravel(), weights=v["weights"])
    return {tuple(k): a for k, a in zip(map(tuple, uniq), s)}


def voxel_corr(d1: dict, d2: dict) -> float:
    keys = list(set(d1) | set(d2))
    a = np.array([d1.get(k, 0.0) for k in keys])
    b = np.array([d2.get(k, 0.0) for k in keys])
    return float(np.corrcoef(a, b)[0, 1])


def height_band_area(v: dict, frame: TreeFrame, band=1.0) -> dict:
    k = np.floor((v["centre"][:, 2] - frame.z0) / band).astype(int)
    s = np.bincount(k - k.min(), weights=v["weights"])
    return {int(k.min() + i): float(x) for i, x in enumerate(s)}


# ------------------------------------------------------- leaf intersections
def _seg_tri(o, e, t, eps=1e-12):
    d = e - o
    v1 = t[:, 1] - t[:, 0]
    v2 = t[:, 2] - t[:, 0]
    p = np.cross(d, v2)
    det = np.sum(v1 * p, axis=1)
    ok = np.abs(det) > eps
    with np.errstate(divide="ignore", invalid="ignore"):
        inv = 1.0 / det
        s = o - t[:, 0]
        u = np.sum(s * p, axis=1) * inv
        q = np.cross(s, v1)
        v = np.sum(d * q, axis=1) * inv
        tt = np.sum(v2 * q, axis=1) * inv
    return ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (tt >= 0) & (tt <= 1)


def tri_tri_intersect(T1, T2):
    """Rows of T1, T2 (k,3,3): True where the two triangles intersect
    (an edge of one crosses the other; coplanar contact is not counted)."""
    hit = np.zeros(T1.shape[0], dtype=bool)
    for A, B in ((T1, T2), (T2, T1)):
        for i, j in ((0, 1), (1, 2), (2, 0)):
            hit |= _seg_tri(A[:, i], A[:, j], B)
    return hit


def intersecting_pairs(v: dict) -> int:
    tri = v["tri"]                          # (n, tpl, 3, 3)
    cen = v["centre"]
    rad = np.max(np.linalg.norm(tri - cen[:, None, None, :], axis=3), axis=(1, 2))
    tree = cKDTree(cen)
    pairs = np.array(sorted(tree.query_pairs(2 * rad.max())), dtype=np.int64)
    if pairs.size == 0:
        return 0
    i, j = pairs[:, 0], pairs[:, 1]
    near = np.linalg.norm(cen[i] - cen[j], axis=1) <= rad[i] + rad[j]
    i, j = i[near], j[near]
    tpl = tri.shape[1]
    hit = np.zeros(len(i), dtype=bool)
    for a, b in itertools.product(range(tpl), range(tpl)):
        hit |= tri_tri_intersect(tri[i, a], tri[j, b])
    return int(hit.sum())


# ------------------------------------------------------------------- main
F1_SEEDS = ((1, 101), (301, 401))          # first seeds of the development runs and of the run of record (WYTHAM.md)


def check_f1_seeds(refs, ports):
    got = sorted(r["seed"] for r in refs), sorted(p["seed"] for p in ports)
    if got not in [(list(range(r, r + 10)), list(range(p, p + 10))) for r, p in F1_SEEDS]:
        raise ValueError("F1 requires reference seeds 1–10 and port seeds 101–110, or 301–310 and 401–410 (run of record)")


def check_f1_settings(runs, area):
    """Historical outputs predate the settings fields and used the default factor two."""
    factors = {r["oversampling_factor"] for r in runs}
    if len(factors) != 1 or not all(math.isfinite(x) and x > 1 for x in factors):
        raise ValueError("inconsistent oversampling factors")
    factor = factors.pop()
    if any(r["requested_area"] != area and not (factor == 2 and r["requested_area"] is None) for r in runs):
        raise ValueError("wrong requested area")
    return factor


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--qsm", required=True)
    ap.add_argument("--targets", required=True, help="demo | f1")
    ap.add_argument("--total-area", type=float, required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--port", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    qsm = QSMBCylindrical.from_mat(a.qsm)
    frame = TreeFrame(qsm)
    ref_paths = sorted(glob.glob(a.ref))
    port_paths = sorted(glob.glob(a.port))
    refs = [load_run(p) for p in ref_paths]
    ports = [load_run(p) for p in port_paths]
    if a.targets == "f1":
        check_f1_seeds(refs, ports)
        factor = check_f1_settings(refs + ports, a.total_area)
    rv = [leaf_values(r, frame) for r in refs]
    pv = [leaf_values(r, frame) for r in ports]
    tg = target_cdfs(a.targets, frame)
    res: dict = {"label": a.label, "n_ref": len(refs), "n_port": len(ports),
                 "ref_files": ref_paths, "port_files": port_paths,
                 "tree_z0": frame.z0, "tree_z1": frame.z1, "crown_radius": frame.crown_radius}
    if a.targets == "f1":
        res["oversampling_factor"] = factor
    checks = {}

    # 1. total leaf area
    port_area = [r["leaf_area_total"] for r in ports]
    ref_area = [r["leaf_area_total"] for r in refs]
    rel_dev = [abs(x - a.total_area) / a.total_area for x in port_area]
    res["total_area"] = {"set": a.total_area, "port": port_area, "ref": ref_area,
                         "port_max_rel_dev": max(rel_dev),
                         "ref_max_rel_dev": max(abs(x - a.total_area) / a.total_area for x in ref_area)}
    checks["total_area_within_1pct"] = bool(max(rel_dev) <= 0.01)

    # 2. KS pooled port vs pooled reference against ref-ref pairs
    res["ks"] = {}
    pairs = list(itertools.combinations(range(len(refs)), 2))
    for name in DIST_NAMES:
        x_p = np.concatenate([v[name] for v in pv])
        w_p = np.concatenate([v["weights"] for v in pv])
        x_r = np.concatenate([v[name] for v in rv])
        w_r = np.concatenate([v["weights"] for v in rv])
        pooled = ks_weighted(x_p, w_p, x_r, w_r)
        rr = [ks_weighted(rv[i][name], rv[i]["weights"], rv[j][name], rv[j]["weights"]) for i, j in pairs]
        p95 = float(np.percentile(rr, 95))
        res["ks"][name] = {"pooled_port_vs_ref": pooled, "ref_pairs_p95": p95,
                           "ref_pairs_median": float(np.median(rr)), "ref_pairs_max": float(np.max(rr)),
                           "n_pairs": len(rr)}
        checks[f"ks_{name}"] = bool(pooled <= p95)

    # 3. targets
    res["target"] = {}
    for name, cdf in tg.items():
        ref_stats = [ks_target(v[name], v["weights"], cdf) for v in rv]
        port_runs = [ks_target(v[name], v["weights"], cdf) for v in pv]
        x_p = np.concatenate([v[name] for v in pv])
        w_p = np.concatenate([v["weights"] for v in pv])
        pooled = ks_target(x_p, w_p, cdf)
        res["target"][name] = {"port_pooled": pooled, "port_runs": port_runs,
                               "ref_runs": ref_stats, "ref_max": max(ref_stats)}
        checks[f"target_{name}"] = bool(pooled <= max(ref_stats))

    # 4. leaf count
    pc = [r["leaf_count"] for r in ports]
    rc = [r["leaf_count"] for r in refs]
    res["leaf_count"] = {"port": pc, "ref": rc, "port_mean": float(np.mean(pc)),
                         "ref_min": min(rc), "ref_max": max(rc), "ref_mean": float(np.mean(rc))}
    checks["leaf_count_mean_in_ref_range"] = bool(min(rc) <= np.mean(pc) <= max(rc))

    # 5. voxel correlation
    vr = [voxel_areas(v) for v in rv]
    vp = [voxel_areas(v) for v in pv]
    rr_c = [voxel_corr(vr[i], vr[j]) for i, j in pairs]
    cross = [voxel_corr(x, y) for x in vp for y in vr]
    res["voxel_corr"] = {"cross_median": float(np.median(cross)), "n_cross": len(cross),
                         "ref_pairs_p05": float(np.percentile(rr_c, 5)),
                         "ref_pairs_median": float(np.median(rr_c)), "n_ref_pairs": len(rr_c)}
    checks["voxel_corr"] = bool(np.median(cross) >= np.percentile(rr_c, 5))

    # 6. intersecting leaf pairs
    ri = [intersecting_pairs(v) for v in rv]
    pi_ = [intersecting_pairs(v) for v in pv]
    res["intersecting_pairs"] = {"port": pi_, "ref": ri, "ref_max": max(ri)}
    checks["intersections"] = bool(max(pi_) <= max(ri))

    # supplementary (not part of the pass rule): leaf area per 1 m height band
    def mean_bands(vs):
        acc: dict = {}
        for v in vs:
            for k, x in height_band_area(v, frame).items():
                acc.setdefault(k, []).append(x)
        return {k: float(np.mean(x)) for k, x in sorted(acc.items())}
    res["supplementary_height_band_area_1m"] = {"port_mean": mean_bands(pv), "ref_mean": mean_bands(rv)}
    res["supplementary_elapsed_s"] = {
        "port": [float(np.asarray(np.load(p)["elapsed_s"])) for p in port_paths],
        "ref": [float(np.asarray(loadmat(p, squeeze_me=True)["elapsed_s"])) for p in ref_paths],
    }

    res["checks"] = checks
    res["pass"] = bool(all(checks.values()))
    Path(a.out).write_text(json.dumps(res, indent=2))
    print(json.dumps({"label": a.label, "pass": res["pass"], "checks": checks}, indent=2))


if __name__ == "__main__":
    main()
