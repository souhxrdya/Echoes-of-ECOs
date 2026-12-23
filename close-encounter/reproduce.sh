#!/bin/sh
# Computes every result and figure of this folder again, with at most four processes at a time. Run from this folder.
# It overwrites results/ and figures/; the prediction files stay as they were committed. Stops at the first command that fails.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
start=$(date +%s)
run() {
    python -B "$@"
    echo "$(( $(date +%s) - start )) s: $*"
}
run study.py develop
run study.py withheld axial
run study.py withheld polar
for part in table octupole refit waveforms; do
    run encounters.py $part
done
for part in scan withheld sizes same evolved; do
    run sphere.py $part
done
for part in solver bound parabola hyperbola star shell love growth vibration low distant rigid scattering late; do
    run checks.py $part
done
run plots.py
