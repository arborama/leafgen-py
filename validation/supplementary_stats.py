# SPDX-License-Identifier: GPL-3.0-or-later
"""Supplementary diagnostics (not part of the pre-registered pass rule).

Reads a compare.py result with more runs and tests, per quantity, whether the
per-run values of the port and of the reference differ in location
(two-sided Mann-Whitney U): leaf count, total area, and each target statistic.

Usage: python -I validation/supplementary_stats.py result.json
"""

import json
import sys

from scipy.stats import mannwhitneyu

r = json.load(open(sys.argv[1]))
rows = [("leaf_count", r["leaf_count"]["port"], r["leaf_count"]["ref"]),
        ("total_area", r["total_area"]["port"], r["total_area"]["ref"]),
        ("intersecting_pairs", r["intersecting_pairs"]["port"], r["intersecting_pairs"]["ref"])]
for k, v in r["target"].items():
    rows.append(("target_" + k, v["port_runs"], v["ref_runs"]))
out = {}
for name, p, q in rows:
    if len(set(p) | set(q)) == 1:
        out[name] = {"note": "all values equal", "value": p[0]}
        continue
    u = mannwhitneyu(p, q, alternative="two-sided")
    out[name] = {"port_median": sorted(p)[len(p) // 2], "ref_median": sorted(q)[len(q) // 2],
                 "n_port": len(p), "n_ref": len(q), "mannwhitney_p": float(u.pvalue)}
print(json.dumps(out, indent=2))
