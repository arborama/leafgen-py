# The outputs of the run of record

The archive `leafgen-py-0.1.0-reference-outputs.zip` sits beside the code in the Zenodo record. It is too large for this
repository. It holds the leaves that LeafGen v1.0.0 and this port placed on six trees on 23 December 2026, ten runs
each, with seeds named before the run (`validation/WYTHAM.md` in the code, "Run of record").

| In the archive | What it is |
|---|---|
| `record_demo/ref_out/demo_seed301.mat` to `310` | LeafGen v1.0.0 in GNU Octave 10.3.0, on LeafGen's example tree |
| `record_demo/port_out/demo_seed401.npz` to `410` | The port, on the same tree |
| `record_wytham/<tree>/ref301.mat` to `310` | LeafGen v1.0.0 in GNU Octave 10.3.0, on five Wytham Woods trees (927e, 416a, 1390b, 1179, 727) |
| `record_wytham/<tree>/port401.npz` to `410` | The port, on the same trees |
| `record_wytham/<tree>/qsm.mat` | The cylinders both programs were given: the fields LeafGen reads, taken from the published model |
| `SHA256SUMS.txt` | sha256 of every file above. The 120 outputs are as in `validation/results/record_outputs.sha256` in the code |
| `README.md`, `LICENSE.txt` | This page, and the licence of the data |

LeafGen's method was not changed for the Octave runs. The changes of syntax they needed are in `validation/octave/` in the code. LeafGen's
example tree itself is not in the archive: take `src/example-data/ExampleQSM.mat` from LeafGen v1.0.0.

## What is in a file

Lengths in metres, areas in square metres. One row to a leaf: start point, direction, normal and scale of the leaf, and
start point of its petiole. `vertices` and `faces` are the mesh of all the leaves together: four vertices and two
triangles to a leaf, numbered from 1.

**Do not use `leaf_parent`.** LeafGen v1.0.0 stores the parent cylinders in a different order from the leaves, and the port
does the same, so the number in a row is not that leaf's parent.

Every file also has the seed, the leaf area reached, the area of a leaf at scale one, the number of leaves and the time taken. All but
the port's example-tree files have the leaf area asked for and the oversampling factor. The example-tree files were made with 50 m² and
a factor of two. Only the port's Wytham files have the number of candidate leaves made and tried. `port_version` reads
`0.1.0.dev0`, the version line of the code that ran.

The files were written by the code at 771f764. Between that commit and 0.1.0 no file in `src/leafgen/` has changed, and
`run_port_demo.py` and `octave/run_reference_demo.m` have each gained one licence comment.

## Score them again

With numpy and scipy, from the root of the code:

```
python -I validation/rescore_record.py <unpacked archive> <LeafGen v1.0.0>/src/example-data/ExampleQSM.mat
```

It checks that every file is the one listed, runs `compare.py` on every tree and holds each number against
`validation/results/record_*.json`. Without the second argument the example tree is not scored, and the script says so.

## Licence and credit

The archive is under the Creative Commons Attribution 4.0 International licence
(CC BY 4.0, https://creativecommons.org/licenses/by/4.0/). The code is GPL-3.0-or-later.

- The trees are from the Wytham Woods data: Calders, K., Verbeeck, H., Burt, A., Origo, N., Nightingale, J., Malhi, Y., Wilkes, P.,
  Raumonen, P., Bunce, R. and Disney, M. (2022). Terrestrial laser scanning data Wytham Woods: individual trees and
  quantitative structure models (QSMs). Version 1.0. Zenodo. https://doi.org/10.5281/zenodo.7307956, CC BY 4.0. **Changed:** of
  each model only the cylinder fields LeafGen reads were kept, and leaves were added by the two programs. The leaves are simulated. No
  leaf was measured. LeafGen's example tree is derived from the same data.
- LeafGen: Mönkkönen, P. (2025). InverseTampere/leafgen: Version 1.0.0. Zenodo. https://doi.org/10.5281/zenodo.15518679; and Mönkkönen, P., Van den Broeck, W.,
  Ali-Löytty, S., Calders, K. and Raumonen, P. (2025). LeafGen: Leaf generation in 3D tree models. Methods in Ecology and Evolution 16(8): 1733-1748.
  https://doi.org/10.1111/2041-210X.70080
- The outputs: Tim Welch, 2026. The LeafGen authors and the Wytham team neither made nor checked them.
