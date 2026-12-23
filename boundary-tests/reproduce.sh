#!/bin/sh
# Computes every number and figure of this folder again, with at most four processes at a time.
# Run from this folder. Logs and part files go to runs/. Stops at the first command that fails.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p runs results figures
start=$(date +%s)

# together <module> <command>...   runs the commands side by side; "a b" is command a with part b
together() {
    module=$1; shift; jobs=""
    for item in "$@"; do
        log="runs/log-$module-$(echo "$item" | tr ' :' '--').txt"
        # shellcheck disable=SC2086
        python -m eco_boundary."$module" $item > "$log" 2>&1 &
        jobs="$jobs $!"
    done
    for job in $jobs; do wait "$job" || { echo "failed: $module, see runs/log-$module-*.txt"; exit 1; }; done
    echo "$(( $(date +%s) - start )) s: $module $*"
}

together study_c inputs "poles 0" "poles 1" "poles 2"
together study_c "poles 3"
together study_c collect
together study_c resolvent love stored predict
for k in seen withheld; do together study_c "evolve $k:0" "evolve $k:1" "evolve $k:2" "evolve $k:3"; done
together study_c moments "star 0.18" "star 0.25"
together study_c stars "rk4 BH:0.2" "rk4 WH2.0005:0.2" "rk4 WH2.005:0.2"
together study_c "rk4 BH:0.1" "rk4 WH2.0005:0.1" "rk4 WH2.005:0.1"
together study_c "rk4 BH:0.05" "rk4 WH2.0005:0.05" "rk4 WH2.005:0.05"
together study_c long

together study_a pair
together study_a "locus 0" "locus 1" signals checks
together study_a "matrix 0" "matrix 1" "matrix 2" "matrix 3"
together study_a "matrix 0:15" "matrix 1:15" "matrix 2:15" "matrix 3:15"
together study_a collect "imitate 0" "imitate 1" "imitate 2"
together study_a "mass BH:other" "mass BH:same" "mass GS:other" "mass GS:same"
together study_a "family 0" "family 1" "family 2" "family 3"
together study_a gather overtones exact demo

together study_b filters
together study_b evolve jitter withheld dual
together study_b histories whole

python -m eco_boundary.plots > runs/log-plots.txt
echo "$(( $(date +%s) - start )) s: finished"
