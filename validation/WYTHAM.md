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
