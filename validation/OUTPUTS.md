# The outputs of the run of record

The archive `leafgen-py-0.1.0-reference-outputs.zip` sits beside the code in the Zenodo record. It is too large for this
repository. It holds the leaves that LeafGen v1.0.0 and this port placed on six trees on 23 December 2026, ten runs
each, with seeds named before the run ([WYTHAM.md](WYTHAM.md#run-of-record-named-before-it-ran)).

| In the archive | What it is |
|---|---|
| `record_demo/ref_out/demo_seed301.mat` to `310` | LeafGen v1.0.0 in GNU Octave 10.3.0, on LeafGen's example tree |
| `record_demo/port_out/demo_seed401.npz` to `410` | The port, on the same tree |
| `record_wytham/<tree>/ref301.mat` to `310` | LeafGen v1.0.0 in GNU Octave 10.3.0, on five Wytham Woods trees (927e, 416a, 1390b, 1179, 727) |
| `record_wytham/<tree>/port401.npz` to `410` | The port, on the same trees |
| `record_wytham/<tree>/qsm.mat` | The cylinders both programs were given: the fields LeafGen reads, taken from the published model |
| `SHA256SUMS.txt` | sha256 of every file above. The 120 outputs are as in `results/record_outputs.sha256` |
| `README.md`, `LICENSE.txt` | This page, and the licence of the data |

LeafGen's method was not changed for the Octave runs. The changes of syntax they needed are in `octave/`. LeafGen's
example tree itself is not in the archive: take `src/example-data/ExampleQSM.mat` from LeafGen v1.0.0.

## What is in a file

Lengths in metres, areas in square metres. One row to a leaf: start point, direction, normal and scale of the leaf, start point of its petiole,
and its parent cylinder. `vertices` and `faces` are the leaf's basic shape, one or two triangles. Also the seed, the leaf area asked for and reached, the
number of candidates and the time taken. `port_version` reads `0.1.0.dev0`, the version line of the code that ran.

The files were written by the code at 771f764. Between that commit and 0.1.0 no file in `src/leafgen/` has changed, and
`run_port_demo.py` has gained one licence comment.

## Score them again

With numpy and scipy, from the root of the code:

```
python -I validation/rescore_record.py <unpacked archive> <LeafGen v1.0.0>/src/example-data/ExampleQSM.mat
```

It runs `compare.py` on every tree and holds each number against `results/record_*.json`. Without the second argument
the example tree is left out.

## Licence and credit

The archive is under the Creative Commons Attribution 4.0 International licence (CC BY 4.0). The code is GPL-3.0-or-later.

- The trees are from the Wytham Woods data: Calders, K. et al. (2022). Terrestrial laser scanning data Wytham Woods: individual trees and
  quantitative structure models (QSMs). Version 1.0. Zenodo. https://doi.org/10.5281/zenodo.7307956, CC BY 4.0. **Changed:** of
  each model only the cylinder fields LeafGen reads were kept, and leaves were added by the two programs. The leaves are simulated. No
  leaf was measured. LeafGen's example tree is derived from the same data.
- LeafGen: Mönkkönen, P. (2025). InverseTampere/leafgen: Version 1.0.0. Zenodo. https://doi.org/10.5281/zenodo.15518679; and Mönkkönen, P., Van den Broeck, W.,
  Ali-Löytty, S., Calders, K. and Raumonen, P. (2025). LeafGen: Leaf generation in 3D tree models. Methods in Ecology and Evolution 16(8): 1733-1748.
  https://doi.org/10.1111/2041-210X.70080
- The outputs: Tim Welch, 2026. The LeafGen authors and the Wytham team neither made nor checked them.
