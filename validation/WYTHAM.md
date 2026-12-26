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

**Result of record.** [All six trees pass on pooled leaves and fail run by run](#run-of-record-named-before-it-ran),
the five Wytham trees at factor eight. The development runs follow, the original ones first.

21 December 2026. At the default factor of two the port **did not pass** the complete validation.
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

The original test remains recorded above. Section 7.1 of the
[pre-registration](https://github.com/arborama/arborama/blob/main/docs/calibration/PREREGISTRATION.md) fixes the area,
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

### Matched retest results

All five development trees passed all 13 checks at factor eight. The
original LeafGen reference remained at v1.0.0 with the same Octave syntax
patch. The port retained the neighbour correction. Driver 13691b9 ran
50 new Octave and 50 new Python cases on the same dedicated Nectar
instance. Files under `results/wytham_<id>_factor8.json` retain every
test statistic and threshold, with file names relative to the run root.

| Tree | Target m² | Python m² | Octave m² | Largest Python error | Checks passed |
| --- | ---: | ---: | ---: | ---: | ---: |
| 927e | 64.1640 | 64.1643–64.1680 | 64.1646–64.1680 | 0.0062% | 13/13 |
| 416a | 103.6715 | 103.6719–103.6750 | 103.6716–103.6752 | 0.0034% | 13/13 |
| 1390b | 85.6366 | 85.6366–85.6407 | 85.6372–85.6396 | 0.0048% | 13/13 |
| 1179 | 37.4742 | 37.4749–37.4776 | 37.4743–37.4784 | 0.0089% | 13/13 |
| 727 | 90.4675 | 90.4690–90.4710 | 90.4676–90.4709 | 0.0039% | 13/13 |

The factor of eight supplies enough attempts even for the densest case
in this sample. Python placed the leaves of 1390b after testing 143,011
to 151,702 candidates, up to 88.91% of the available proposals. Tree 727
used up to 24.75%. A lower budget can be exhausted after collision
rejections even when Octave and Python agree closely. No output was
rescaled. Both implementations stopped on reaching the original area.

All 50 Python runs had zero intersecting pairs. Two reference runs had
one pair each (1390b seed 8 and 416a seed 5). Verification checked the
original QSM arrays, mesh area from triangle cross products, file seeds
and settings. Rescoring with the pre-change comparison script reproduced
every statistic, threshold and verdict. The factor field is new metadata.

Use factor eight explicitly for this F1 configuration. The package default
and published demo stay at two. The result covers the five development
trees. It does not guarantee capacity on unseen trees. Record the realised
area for each future simulation and flag a shortfall before using its
foliage as truth. No confirmatory model or release was produced.

## Run of record, named before it ran

23 December 2026. The factor of eight and the neighbour correction were both
chosen after failures had been seen, and the runs that passed reused earlier
seeds. The result of record is therefore one new run with seeds not used
before: **Octave 301 to 310 and Python 401 to 410**, on the example tree at
its published settings (factor two) and on the five Wytham trees at factor
eight. The port's code is that of a3c1f17. Thresholds, trees, areas and
targets are unchanged.

The target check is read on the port's ten runs pooled (decided the same day,
before this run). The run-by-run reading is published beside it. Whatever the
run gives stands. Seeds are not replaced.

```
WORK=<dir> REF=301 PORT=401 validation/run_all.sh
python -I validation/run_wytham.py --factor 8 --ref-seed 301 --port-seed 401
```

### Result: pass on pooled leaves, fail run by run

Finished 23 December 2026, 05:43 NZDT: 60 Octave 10.3.0 runs and 60 port runs, no seed replaced, no run repeated. The
example tree and all five Wytham trees pass every check of the registered rule, with the target check read on the pooled
leaves. The records are `results/record_demo.json` and `results/record_wytham_*.json`.

**Run by run, every tree fails the target check.** The table counts the port runs, of ten, whose statistic is larger than
the largest of the ten Octave runs.

| Tree | Relative height | Inclination | Azimuth | Leaf area |
|---|---|---|---|---|
| Example | 2 | 1 | 0 | 2 |
| 1179 | 1 | 2 | 1 | 1 |
| 1390b | 2 | 1 | 2 | 0 |
| 416a | 2 | 1 | 1 | 1 |
| 727 | 0 | 0 | 2 | 0 |
| 927e | 4 | 2 | 2 | 0 |

That is 30 of 240 (12.5%). Two identical generators would give about 1 in 11 (9%), since any one of eleven runs is equally
likely to be the largest. The pass therefore depends on the pooled reading. With four targets to a tree, about 94% of
trees would fail run by run even with identical generators, if the targets were independent.

The other checks do not depend on that choice: leaf area is within 0.01% of the area set, mean leaf counts lie inside the Octave
range, and no port run has an intersecting pair (the Octave runs have at most one).

The driver stopped at its scoring step, because `compare.py` still accepted only the seeds of the first runs. All 100 Wytham
runs were already queued and finished. The guard now also accepts the seeds named above, and the scores come from the unchanged
rule. `summary.json` was therefore not written by the driver.
