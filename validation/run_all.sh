#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Full validation test on LeafGen's example tree (demo settings).
#
#   WORK=<scratch dir> [REF=1 PORT=101] validation/run_all.sh     (REF, PORT: first of the ten seeds)
#
# Needs: git, GNU Octave (10.3.0 was used), Python with numpy and scipy.
# Steps:
#   1. clone LeafGen, check out v1.0.0 (commit 186efb8) unmodified;
#   2. make an Octave copy with validation/octave/leafgen-v1.0.0-octave-compat.patch
#      (syntax only: string concatenation in an assert message, char comparisons,
#      max(...,'all'); no change to the method);
#   3. ten reference runs in Octave (seeds 1-10 by default) and ten port runs (101-110);
#   4. validation/compare.py applies the pass rule.
set -euo pipefail
: "${WORK:?set WORK to a scratch directory}"
REF="${REF:-1}"; PORT="${PORT:-101}"
HERE="$(cd "$(dirname "$0")/.." && pwd)"
mkdir -p "$WORK"/{ref_out,port_out,results}
if [ ! -d "$WORK/leafgen_src" ]; then
  git clone -q https://github.com/InverseTampere/leafgen "$WORK/leafgen_src"
  git -C "$WORK/leafgen_src" checkout -q v1.0.0
fi
test "$(git -C "$WORK/leafgen_src" rev-parse HEAD)" = 186efb82efe69fef190fa14625f0110ee4d857ba
if [ ! -d "$WORK/leafgen_octave" ]; then
  git clone -q "$WORK/leafgen_src" "$WORK/leafgen_octave"
  git -C "$WORK/leafgen_octave" checkout -q 186efb82efe69fef190fa14625f0110ee4d857ba
  git -C "$WORK/leafgen_octave" apply "$HERE/validation/octave/leafgen-v1.0.0-octave-compat.patch"
fi
cd "$HERE/validation/octave"
for s in $(seq "$REF" $((REF + 9))); do
  ( octave-cli --eval "run_reference_demo('$WORK/leafgen_octave/src', $s, '$WORK/ref_out/demo_seed$(printf %02d "$s").mat')" \
      > "$WORK/ref_out/demo_seed$(printf %02d "$s").log" 2>&1 ) &
done
wait
cd "$HERE"
for s in $(seq "$PORT" $((PORT + 9))); do
  python -I validation/run_port_demo.py "$WORK/leafgen_src/src" "$s" "$WORK/port_out/demo_seed$s.npz"
done
python -I validation/compare.py --qsm "$WORK/leafgen_src/src/example-data/ExampleQSM.mat" \
  --targets demo --total-area 50 \
  --ref "$WORK/ref_out/demo_seed*.mat" --port "$WORK/port_out/demo_seed*.npz" \
  --label "example tree, demo settings" --out "$WORK/results/demo.json"
