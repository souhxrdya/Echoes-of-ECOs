#!/bin/sh
# Computes every result and figure of this folder again, in 7 to 9 minutes on four cores. Run from this folder, in a copy of the repository: it overwrites results/ and figures/, except results/foresee_prediction.json and
# results/foresee_outcome_first.json, which are records of the commit e0a358f. Two halves that do not need each other run at the same time, each with WORKERS processes (2 if not set).
# Stops with an error if a command fails; the half that is still running finishes its work.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONIOENCODING=utf-8 WORKERS=${WORKERS:-2}
start=$(date +%s)
run() {
    python -B "$@"
    echo "$(( $(date +%s) - start )) s: $*"
}
(
    for part in balance average sweeps stairs passage; do run heating.py $part; done
    for part in depth reflectivity limit rotating caught; do run inspiral.py $part; done
) &
one=$!
(
    for part in depth friction range switch budget thermal; do run tides.py $part; done
    for part in loop trial verify; do run foresee.py $part; done
    run inspiral.py library
) &
two=$!
wait $one
wait $two
if [ -z "$NO_FIGURES" ]; then run plots.py; fi
