#!/bin/sh
# Computes every result and figure of this folder again, with at most four processes at a time. Run from this folder.
# It overwrites results/ and figures/; the three prediction files stay as they were committed. Stops at the first command that fails.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
start=$(date +%s)
for command in develop withheld withheld_more withheld_second withheld_third tails curves extraction transfer budget audit old_cut recover; do
    python -B study.py $command
    echo "$(( $(date +%s) - start )) s: $command"
done
python -B checks.py
python -B plots.py
echo "$(( $(date +%s) - start )) s: finished"
