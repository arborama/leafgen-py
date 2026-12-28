# leafgen-py

An **unofficial** Python port of the QSM direct method of
[LeafGen](https://github.com/InverseTampere/leafgen), the MATLAB package by
Mönkkönen, Van den Broeck, Ali-Löytty, Calders and Raumonen for generating
foliage on 3D tree models. It needs only numpy and scipy.

This port is not made, endorsed or checked by the LeafGen authors. Please cite
their paper and code release (see [Credit](#credit)), not this port alone.

Ported from LeafGen **v1.0.0** (commit `186efb82efe69fef190fa14625f0110ee4d857ba`).

## Test result: pass on pooled leaves, fail run by run

The port was tested against LeafGen itself on six trees: LeafGen's example tree
and five from Wytham Woods, with ten runs of each program on each tree
(23 December 2026, seeds named before the run). The result depends on how one
of the checks, the leaves against the distributions they were asked to follow,
is read:

| Reading of the target check | Result |
|---|---|
| The port's ten runs pooled. This rule was fixed before this run, after earlier runs had shown that the choice matters | **All six trees pass every check** |
| Each run on its own | **All six trees fail this check.** 30 of 240 port statistics are larger than the largest of LeafGen's ten; two identical generators would give about 22 |

Pooling is the easier reading, because ten runs together scatter less than one.
Run by run, a perfect copy would usually fail too: with four targets to a tree,
about 94% of trees would have at least one port run above LeafGen's largest,
if the targets were independent. The registered text did not say which reading
applies, and the study logs the choice as a departure from its rules (entry D3).

The other checks are read as written before any result, and all pass.
On the Wytham trees both programs were run with an oversampling factor of eight. At LeafGen's
default of two, both programs fell short of the leaf area asked for on two of
the five, so the port did not pass there. Details and earlier failures:
[validation/WYTHAM.md](validation/WYTHAM.md) and [Validation](#validation).

The scores are in `validation/results/record_*.json`. All 120 output files, 60
from LeafGen and 60 from the port, come with this release on Zenodo, and their
sha256 values are in `validation/results/record_outputs.sha256`.
[validation/OUTPUTS.md](validation/OUTPUTS.md) says what is in them and how to
score them again. The test was registered for the [Arborama calibration
study](https://github.com/arborama/arborama/blob/main/docs/calibration/PREREGISTRATION.md).

## Version

Version 0.1.0 is on Zenodo: [doi:10.5281/zenodo.25682257](https://doi.org/10.5281/zenodo.25682257).

This is 0.1.0, the first release. It ports LeafGen **v1.0.0** and nothing later.
LeafGen has moved on since: its release of 23 December 2026 is
[v1.4.1](https://github.com/InverseTampere/leafgen/releases/tag/v1.4.1), and
none of its changes after v1.0.0 are here. For new work in MATLAB, use LeafGen
itself. Some of those changes correct errors of v1.0.0 that this port still has:
see [How close is it to LeafGen?](#how-close-is-it-to-leafgen).

`leafgen.__version__` still reads `0.1.0.dev0`. The package's code is, byte for
byte, the code that was tested, and the study records its sha256, so that line
was left alone. `importlib.metadata.version("leafgen-py")` gives 0.1.0.

## Licence

LeafGen is free software under the GNU General Public License, version 3 or
(at your option) any later version. This port is a translation of LeafGen's
code, so it is a derivative work and carries the same licence:
**GPL-3.0-or-later** (see `LICENSE` and `NOTICE`). It must not be merged into
code under a licence that is incompatible with the GPL.

## What is ported

Only what LeafGen's **QSM direct method** needs (`generate_foliage_qsm_direct`):

| LeafGen file(s) | Port |
|---|---|
| `qsm-direct-method/generate_foliage_qsm_direct.m`, `sample_leaf_sizes.m`, `sample_leaf_orientations.m`, `add_leaves_qsm.m`, `check_inputs_direct.m` | `leafgen/direct.py`, checks in `leafgen/distributions.py` |
| `common-functions/fun_leaf_area_density.m`, `generate_bin_edges.m` (equal-width bins), `fun_leaf_orientation.m` | `leafgen/distributions.py` |
| `common-functions/preprocess_cylinders.m`, `calculate_relative_distance_along_subbranch.m`, `calculate_compass_direction.m` | `leafgen/cylinders.py` |
| `common-functions/rotation_matrix.m` | `leafgen/geometry.py` |
| `classes/@QSMBCylindrical` (construction from a TreeQSM struct, uncompress, `get_block_properties`, `toVoxels`, `cylinder_triangle_intersect`) | `leafgen/qsm.py` |
| `classes/@CubeVoxelization` | `leafgen/voxel.py` |
| `classes/@LeafModelTriangle` (add, intersect, geometry), OBJ export | `leafgen/leaves.py`, `leafgen/io.py` |

Options covered:

- leaf area density (LADD): relative height and relative distance along the
  sub-branch as `uniform`, `polynomial`, `polynomialmixture`, `weibull`,
  `weibullmixture`, `beta`, `betamixture`; compass direction as `uniform`,
  `vonmises`, `vonmisesmixture`;
- leaf inclination: `uniform`, `spherical`, `dewit`, `beta`, `constant`;
  leaf azimuth: `uniform`, `vonmises`, `constant`;
- leaf size: `constant`, `uniform`, `normal`;
- any triangle-mesh leaf shape, petiole length limits, intersection
  prevention on or off, and the oversampling factor.

Not ported: the canopy hull method, the leaf cylinder library method,
phyllotaxis, user-given petiole direction distributions, the plotting
functions, and the QSM export functions.

## Use

```
pip install .
```

```python
import numpy as np
import leafgen

qsm = leafgen.QSMBCylindrical.from_mat("ExampleQSM.mat")   # a TreeQSM .mat file
leaf = {
    "vertices": [[0, 0, 0], [-0.04, 0.02, 0], [0, 0.10, 0], [0.04, 0.02, 0]],
    "triangles": [[1, 2, 3], [1, 3, 4]],          # 1-based, as in LeafGen
    "petioleLengthLimits": [0.08, 0.10],
}
target = {
    "dTypeLADDh": "beta", "pLADDh": [22, 3],
    "dTypeLADDd": "weibull", "pLADDd": [3.3, 2.8],
    "dTypeLADDc": "vonmises", "pLADDc": [5 / 4 * np.pi, 0.1],
    "dTypeLODinc": "spherical", "fun_pLODinc": lambda h, d, c: [],
    "dTypeLODaz": "uniform", "fun_pLODaz": lambda h, d, c: [],
    "dTypeLSD": "normal", "fun_pLSD": lambda h, d, c: [0.004, 0.00025 ** 2],
}
leaves, qsm = leafgen.generate_foliage_qsm_direct(qsm, target, leaf, 50, seed=1)
leafgen.export_leaves_obj(leaves, "leaves.obj")
```

The arguments mirror LeafGen's: `target` uses LeafGen's field names, and the
`fun_p*` entries are functions of relative height, relative distance along the
sub-branch and compass direction. `prevent_intersections` and
`oversampling_factor` match LeafGen's `PreventIntersections` and
`OverSamplingFactor`.

## How close is it to LeafGen?

The port follows LeafGen v1.0.0 closely. The distributional test below
checks how closely the outputs agree. (The source files refer to this section as
the notes.)

**Errors of v1.0.0 that the port keeps.** LeafGen had corrected all of these by
v1.4.1. The port keeps them because v1.0.0 is what it was tested against:

- the mean leaf size of the `uniform` size distribution is `(b - a) / 2`, where
  `(a + b) / 2` is right. This changes how the leaf area is shared among the
  cylinders, so do not use `uniform` leaf sizes with this port for new work;
- a cylinder whose share of the leaf area is less than one mean leaf gets no
  leaf, and the others lose the part left over. A larger oversampling factor
  makes this loss smaller;
- the "maximum petiole length" used to size the voxel grid is a squared length
  (LeafGen's correction is commit
  [e25bbde4](https://github.com/InverseTampere/leafgen/commit/e25bbde4ee662d2d0c5904d3903fceec6a76ecce),
  23 December 2026). With petioles shorter than 1 m the grid's margin round the
  tree is narrower than was meant, and with longer ones it is wider. Leaves
  outside the grid are counted in the nearest edge voxel, so no neighbour is
  missed;
- the `nBins` options are tested under one field name and read under another;
- leaf parent indices are mapped through the un-shuffled list, so `leaf_parent`
  is not the leaf's real parent. The leaves themselves are not affected.

LeafGen now also leaves the trunk (branch 1) without leaves unless told
otherwise. v1.0.0 and this port put leaves on it.

Other behaviours of v1.0.0 kept here include

- the tree bounding box adds the cylinder radius to both corners;
- split cylinders get the relative-position step, not the cumulative value.

The following differences matter when reproducing the comparisons.

- **Leaf neighbours.** The initial port retained the original neighbour
  reuse behaviour. During Wytham validation two accepted leaves intersected
  earlier leaves that were missing from the search. From a3c1f17 the port
  checks which voxel the leaf list came from independently of the cylinder
  list. The Octave reference keeps the original behaviour, and so does LeafGen
  v1.4.1.

- **Random numbers.** The port uses numpy's generator, so a run with a given
  seed does not reproduce a MATLAB or Octave run leaf for leaf. Equivalence is
  tested on distributions (below).
- **Precision.** LeafGen keeps the QSM geometry in single precision. The port
  rounds the QSM inputs to single precision, then computes in double.
- **Speed.** The intersection tests are vectorised over neighbours, with an
  exact pre-filter that skips cylinder-triangle pairs that cannot meet; the
  true/false result is the same as the original loop. On LeafGen's example
  tree a run takes about 13 s, against about 580 s for LeafGen in GNU Octave
  10.3.0 on the same machine. These are elapsed times: the Octave runs were ten
  at once and the port's one after another, so the ratio is only a rough guide.
- **`asin` of an argument above 1** (thin cylinders in the voxelization) is
  complex in MATLAB and Octave; its use there resolves to the minimum of 3
  ring points, which the port uses directly.

## Validation

The initial port was tested against LeafGen's own output with the test written for
the Arborama calibration study before any result was seen. The scripts are in
`validation/`; `validation/run_all.sh` repeats the original example test with the current port.

**Reference.** LeafGen v1.0.0, unmodified in method, run in GNU Octave 10.3.0
on LeafGen's example tree (`src/example-data/ExampleQSM.mat`) with the
settings of the published demo script `main_qsm_direct.m` (de Wit
inclination, uniform azimuth, normal leaf size, beta / Weibull / von Mises
LADD, 50 m² of leaves), ten runs with seeds 1 to 10. Octave needed three kinds
of syntax change, none touching the method; they are listed in
`validation/octave/leafgen-v1.0.0-octave-compat.patch`:

1. a string built with `"..." + "..."` inside an `assert` message;
2. `lengthType == "..."` comparisons of character strings of different
   lengths, replaced by `strcmp` (same result);
3. `max(..., [], 'all')` and `min(..., [], 'all')`, replaced by the maximum
   or minimum of the flattened array.

No foliage output for these inputs is published with LeafGen (the repository
and the Zenodo code record hold code and example inputs only, and the paper's
one supporting file describes the distribution functions; checked 22 December
2026), so the reference is the ten Octave runs.

**Port.** Ten runs, seeds 101 to 110, same inputs and settings.

**What is compared**, per run: leaf-area-weighted distributions of leaf
centre height relative to tree height, horizontal distance of the leaf centre
from the stem axis relative to crown radius, leaf normal inclination, leaf
normal azimuth and single-leaf area; total leaf area; leaf count; the number
of intersecting leaf pairs; leaf area per 0.5 m voxel.

**Pass rule** (all must hold): every port run within 1% of the set total
area; for each distribution, the KS statistic between pooled port and pooled
reference leaves no larger than the 95th percentile of the 45 reference-pair
statistics; for each distribution with a user-set target, the statistic
between the pooled port leaves and the target no larger than the largest
reference-run statistic; mean port leaf count within the range of the
reference runs; median voxel correlation over the 100 port-reference pairs at
least the 5th percentile of the 45 reference-pair correlations; no port run
with more intersecting leaf pairs than the most in any reference run.

### Result: pass (example tree, demo settings)

| Check | Port | Reference | Limit | Pass |
|---|---|---|---|---|
| Total leaf area, largest deviation from 50 m² | 0.0054% | 0.0079% | ≤ 1% | yes |
| KS, relative height (pooled port v pooled reference) | 0.0022 | 95th pct of pairs 0.0104 | ≤ 0.0104 | yes |
| KS, relative distance from stem axis | 0.0020 | 0.0118 | ≤ 0.0118 | yes |
| KS, normal inclination | 0.0066 | 0.0284 | ≤ 0.0284 | yes |
| KS, normal azimuth | 0.0034 | 0.0166 | ≤ 0.0166 | yes |
| KS, single-leaf area | 0.0057 | 0.0142 | ≤ 0.0142 | yes |
| Target, relative height (beta 22, 3) | 0.0301 | largest run 0.0338 | ≤ 0.0338 | yes |
| Target, inclination (de Wit 1, 2) | 0.0209 | 0.0442 | ≤ 0.0442 | yes |
| Target, azimuth (uniform) | 0.0026 | 0.0123 | ≤ 0.0123 | yes |
| Target, leaf area (normal 0.004, 0.00025², area-weighted) | 0.0042 | 0.0107 | ≤ 0.0107 | yes |
| Mean leaf count | 12,506.3 | range 12,497 to 12,508 | inside range | yes |
| Voxel leaf area correlation | median 0.9793 (100 pairs) | 5th pct of pairs 0.9759 | ≥ 0.9759 | yes |
| Intersecting leaf pairs, most in a run | 0 | 0 | ≤ 0 | yes |

Full numbers: `validation/results/demo_preregistered_10ref_10port.json`.

Reading of the rule: "the port's realised leaves" in the target check is
taken as the pooled port leaves, matching the pooled comparison in the KS
check. Taken run by run instead (every port run no larger than the largest
reference run), two checks would fail on this sample: relative height (one
port run 0.0341 against 0.0338) and leaf area (three port runs, up to 0.0171,
against 0.0107). Under that reading, even two identical generators fail each
target about half the time, since the largest of ten port runs exceeds the
largest of ten reference runs with probability one half. The per-run values are
in the results file.

Definitions used by `validation/compare.py`: leaf centre is the area centroid
of the leaf's triangles; tree height runs from the lowest to the highest
cylinder end point of the QSM; the stem axis is the polyline through the
branch-1 cylinders; crown radius is the largest horizontal distance of any
cylinder end point from the stem axis (a per-tree constant, which does not
change a KS statistic); voxels are 0.5 m cubes; intersecting pairs are found
with an edge-triangle test independent of the port's code. The leaf-size
target is written area-weighted (density proportional to a·f(a)) because the
realised distribution is area-weighted.

**Negative controls.** Two deliberately wrong versions of the port, ten runs
each, are caught by the same test: leaves placed without intersection checks
(2,357 to 2,487 intersecting pairs per run; fails) and uniform instead of de
Wit inclination (KS 0.314 against 0.028; fails).
(`validation/results/negctl_*.json`)

**Supplementary, not part of the pass rule.** Ten more reference runs (seeds
11 to 20) and thirty more port runs (seeds 111 to 140): the test still passes
on 20 reference and 40 port runs. Per-run values compared by a two-sided
Mann-Whitney test: leaf count p = 0.78, total area p = 0.77, target
statistics p = 0.03 (relative height; port median 0.0315, reference 0.0306),
0.61, 0.71 and 0.59. The relative-height value is not significant after a Holm
correction over the six comparisons; the direct KS between pooled port and
pooled reference heights is 0.0020 against a pair 95th percentile of 0.0104.
Leaf area per 1 m height band agrees to within 0.1 m² in every band.
(`validation/results/demo_supplementary_*.json`)

**Retest of seed 210.** An independent check of the initial port, with seeds 201
to 210, found one intersecting leaf pair in seed 210. The failure repeats on that
version (0e013d1) and is gone since the neighbour correction (a3c1f17): no run of
the ten has an intersecting pair, and seeds 201 to 209 place the same leaves as
before. The ten corrected runs pass all 13 checks against the ten Octave runs with
the target check read on pooled leaves. Read run by run, three of the four targets
fail (relative height, azimuth and leaf area). This is a development run
(`validation/results/demo_seed210_retest.json`).

**Run of record.** Ten new runs of each program, with seeds named before they ran (Octave 301 to 310, port 401 to 410), on
this tree and on the five Wytham trees, 23 December 2026. All six trees pass with the target check read on pooled leaves. Read
run by run, all six fail it: 30 of 240 port statistics exceed the largest Octave one, where two identical generators would give
about 22. See [the record](validation/WYTHAM.md#run-of-record-named-before-it-ran).

### Wytham Woods development test

The [five-tree procedure](validation/WYTHAM.md) uses the same checks on
optimised run 1 for five Wytham development trees, with spherical inclination
and tree-specific area targets. **All five passed, on pooled leaves, with
the matched oversampling factor of eight.** The original factor of two left two trees
below their area targets even after the neighbour correction. The demo
uses its original settings. See the [development history](validation/WYTHAM.md)
and [matched retest](validation/WYTHAM.md#matched-retest-results).

## Tests

```
pip install -e ".[test]"
pytest
```

## Credit

To cite the port itself, use `CITATION.cff`, together with LeafGen's paper and code:

- Parts of LeafGen that are ported here come from the earlier packages QSM-FaNNI
  (Markku Åkerblom) and QSM-Blocks; see `NOTICE`.
- LeafGen code: Mönkkönen, P. (2025). InverseTampere/leafgen: Version 1.0.0.
  Zenodo. doi:10.5281/zenodo.15518679. GPL-3.0-or-later.
  https://github.com/InverseTampere/leafgen
- LeafGen method: Mönkkönen, P., Van den Broeck, W., Ali-Löytty, S.,
  Calders, K. and Raumonen, P. (2025). LeafGen: Leaf generation in 3D tree
  models. *Methods in Ecology and Evolution* 16(8): 1733–1748.
  doi:10.1111/2041-210X.70080
- LeafGen's example tree, used in the validation and not included here, is
  derived from the Wytham Woods data: Calders, K. et al. (2022). Terrestrial
  laser scanning data Wytham Woods: individual trees and quantitative
  structure models (QSMs). Zenodo. doi:10.5281/zenodo.7307956 (CC BY 4.0).
- GNU Octave (https://octave.org) ran the reference.
