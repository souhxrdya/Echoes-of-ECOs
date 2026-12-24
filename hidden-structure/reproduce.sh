#!/bin/sh
# Computes every result and figure of this folder again with three processes, in about two hours. Run from this folder, in a copy of the repository: it overwrites results/ and figures/, except
# results/foresee_prediction.json, which is a record of the commit 8ac93ff and is only compared. Stops at the first command that fails.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
start=$(date +%s)
run() {
    python -B "$@"
    echo "$(( $(date +%s) - start )) s: $*"
}
run shoot.py
run scale.py
run radial.py
run second.py
run damping.py
run neighbours.py
for part in stars relation; do
    run audit.py $part
done
for part in core published hybrids heavy limit needed; do
    run crossing.py $part
done
for part in toy directions; do
    run families.py $part
done
for part in moments window rate layer; do
    run laws.py $part
done
for part in moments radii centre split elastic; do
    run newton.py $part
done
for part in surface radius third fourth slopes masses rising inwards reach gravastars; do
    run bounds.py $part
done
run foresee.py check
for part in waves compare fit; do
    run passage.py $part
done
run inspiral.py
run plots.py
