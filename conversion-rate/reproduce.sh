#!/bin/sh
# Computes every result and figure of this folder again with three processes, in about a quarter of an hour. Run from this folder, in a copy of the repository: it overwrites results/ and figures/, except
# results/foresee_prediction.json, which is a record of the commit 9087b72 and is only compared. Stops at the first command that fails.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONIOENCODING=utf-8
start=$(date +%s)
run() {
    python -B "$@"
    echo "$(( $(date +%s) - start )) s: $*"
}
for part in newton modes disc whole jump stars viscosity finite; do
    run tide.py $part
done
run flows.py
for part in boundaries rates strong; do
    run kinetics.py $part
done
for part in budget swing weak rmode; do
    run front.py $part
done
run layers.py
for part in weights paths fates real sweep; do
    run ringing.py $part
done
run foresee.py verify
if [ -z "$NO_FIGURES" ]; then run plots.py; fi
