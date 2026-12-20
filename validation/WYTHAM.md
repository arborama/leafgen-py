# Wytham F1 development check, 20 December 2026

These operational choices precede the first Wytham validation run. This
tests the LeafGen port only. Keep the study's original acceptance rules.

Use Calders et al. [data](https://zenodo.org/records/7307956) (CC BY 4.0)
and [paper](https://doi.org/10.1002/2688-8319.12197). From the 835 inside
trees in trees_summary.csv use DBH_TLS_[m] >= 0.10, Dead N, empty code
(588 trees). Sort ascending by Hgt_pts_[m] then TLS_ID as text, split
with numpy.array_split into thirds. Permute high, middle, low in that
order with one default_rng(20261220). Reserve first 10 of each for
development, next 67/67/66 for confirmation. Take the first five development
trees cycling high, middle, low by rank (927e, 416a, 1390b, 1179, 727).
Only access optimised run 1 for those five. Use a separate default_rng
with the same seed for Uniform(2.8, 5.9) LAI draws in that order. For this
test use the authors' VerticalCrownProjectedArea_pts_[m2] multiplied by
LAI. These are validation inputs, not the later surface-based truth metrics.

Keep the published demo geometry and targets, changing inclination to
spherical and area to the per-tree value. Test all four applicable target
CDFs. The Weibull distribution along a sub-branch does not specify the
horizontal distance to the stem. Use independent seeds 1–10 for Octave
and 101–110 for Python, identical converted cylinders, no reordering,
translation, fitting or filtering. Require all checks on all trees.

Run wytham.py beside analysis_and_figures.zip and central.zipdir (bytes
39472397759–39473754046 inclusive of DATA_QSM_opt.zip from record 7307956).
It verifies the analysis archive MD5 and each selected member's name, length
and CRC32. The large archive is never hashed in full. Keep roster.json
separate from the run. Copy pilot.json and its five MAT files into raw/
in a fresh work directory. With the same LeafGen checkouts as run_all.sh
in the parent directory, run python -I /path/to/validation/run_wytham.py
from the work directory with octave-cli on PATH. Keep one worker controller
per directory. Re-running resumes completed seeds with matching inputs.

With conda, activate the environment first so Octave can locate its standard
library. The driver checks this before launching the two queues. The five
comparison.json files record the individual checks, including both sets of
realised areas. A completed job can fail the scientific test. Read summary.json
for the five verdicts. A missing summary means the test is incomplete.

## Development results

21 December 2026. The port **did not pass** the complete validation.
The Nectar runs used GNU Octave 10.3.0, Python 3.12.15, NumPy 2.5.5,
SciPy 1.18.1 and [LeafGen v1.0.0](https://doi.org/10.5281/zenodo.15518679).
All runs used intersection prevention and LeafGen's default oversampling
factor of two. There were ten runs per implementation on each tree. The
initial Python run used the port at 0e013d1 with the F1 driver, recorded at
da015f9. Rescoring all 100 saved outputs with da015f9 reproduced every
comparison. The 50 Octave reference files remained unchanged for the retest.

| Tree | Initial failures | Retest at a3c1f17 | Area set (m²) | Port after correction (m²) | Octave (m²) |
| --- | --- | --- | ---: | ---: | ---: |
| 927e | None | Pass | 64.164 | 64.164–64.168 | 64.164–64.166 |
| 416a | Intersection | Pass | 103.672 | 103.672–103.675 | 103.672–103.675 |
| 1390b | Area | Area fails | 85.637 | 50.119–51.351 | 50.428–51.315 |
| 1179 | None | Pass | 37.474 | 37.474–37.478 | 37.474–37.479 |
| 727 | Area and intersection | Area fails | 90.467 | 87.976–89.281 | 87.758–89.034 |

The full comparisons are in `results/wytham_<id>.json` and
`results/wytham_<id>_corrected.json`. The corrected demo passed all
checks (`results/demo_corrected.json`). The earlier demo and negative
controls remain the results of the original port.

Both initial intersection failures involved seed 103. Independent mesh
tests identified zero-based leaf pairs 11156 and 16738 on 416a, and
4178 and 15073 on 727. Replaying each seed produced identical geometry.
In both cases the earlier leaf belonged to the correct voxel neighbourhood
and triggered the direct triangle test, but was absent from the candidate
list. A cylinder rejection in a new voxel could advance the remembered
voxel before its leaf list was fetched. A retry in that voxel could then
use the previous voxel's list. This behaviour was retained from v1.0.0
in the initial port. The correction tracks the last leaf lookup separately.
It deliberately differs from the reference on this code path. The original
Octave implementation and the validation rules have not been edited.

In the rerun, 50 Python development outputs and ten demo outputs were
generated anew. All five development trees passed all distribution, count,
voxel and intersection checks. The set area must be reached within 1% in
**every** port run. All ten port runs on each of 1390b and 727 fell short,
with maximum relative shortfalls of 41.47% and 2.75%. LeafGen can exhaust
the finite candidate list before reaching the set area. The same shortfalls
occurred in the reference range. A switch to Octave will not by itself make
the achieved area equal to the requested area. No tree was replaced and no
area target, distribution, seed or threshold was adjusted.

## Development follow-up, 21 December 2026

The original test remains recorded above. Section 7.1 fixes the area,
inclination, trees and acceptance test. Implementation settings are
recorded before A0. To test candidate exhaustion, use the published
`OverSamplingFactor` option with **8 for both implementations on all
five development trees**. Keep all seeds, QSMs, distributions, collision
checks and scoring rules unchanged. Retain two for the published demo.
This is a development choice made after seeing the earlier failures.

In local exploratory diagnostics using seed 101, factor four reached
90.471 m² on 727 and 68.169 m² on 1390b. Factor eight reached 85.637 m²
on 1390b after trying 149,215 of 170,577 candidates. A separate diagnostic
with a wider height distribution (beta 8,3) and factor two reached 85.059 m².
It would change the height target and was discarded. These diagnostics
are excluded from scoring. Only matched runs on the study instance count.

Use a fresh working directory beside the two original checkouts, with
the same verified raw files, and run
`python -I /path/to/validation/run_wytham.py --factor 8`.
The factor scales the proposed area budget, not the requested leaf area.
The driver records it with the requested area in each output, locks the
working directory to these settings and rejects mismatched comparisons.
