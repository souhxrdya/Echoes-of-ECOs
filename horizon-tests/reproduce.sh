#!/bin/sh
# Computes every result and figure of this folder again with three processes. Run from this folder, in a copy of the repository: it overwrites results/ and figures/, except
# results/foresee_prediction.json and results/foresee_outcome_first.json, which are records of the commit e0a358f. Stops at the first command that fails.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONIOENCODING=utf-8
start=$(date +%s)
run() {
    python -B "$@"
    echo "$(( $(date +%s) - start )) s: $*"
}
for part in balance average sweeps stairs passage; do
    run heating.py $part
done
for part in depth friction range switch budget thermal; do
    run tides.py $part
done
for part in depth reflectivity limit rotating caught; do
    run inspiral.py $part
done
for part in loop trial verify; do
    run foresee.py $part
done
if [ -z "$NO_FIGURES" ]; then run plots.py; fi
