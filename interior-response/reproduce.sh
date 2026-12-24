#!/bin/sh
# Computes every result and figure of this folder again with three processes. Run from this folder. It overwrites results/ and figures/, except the two files of predictions,
# which are records of the commits 763eacd and f756a9a and are only compared. Stops at the first command that fails.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
start=$(date +%s)
run() {
    python -B "$@"
    echo "$(( $(date +%s) - start )) s: $*"
}
for part in table benchmark weak octupole equal reference; do
    run stars.py $part
done
for part in waves stars twins equal octupole curves resolution; do
    run ladder.py $part
done
run stars.py closed
for part in newton bodies; do
    run radii.py $part
done
run order.py
for part in benchmark stars; do
    run transition.py $part
done
for part in waves speeds approach; do
    run whirl.py $part
done
for part in forecast hidden wall absorption; do
    run limits.py $part
done
for part in waves predict check again predict2 check2 why; do
    run withheld.py $part
done
for part in run compare surface pmode; do
    run in_time.py $part
done
run plots.py
