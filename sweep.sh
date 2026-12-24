#!/usr/bin/env bash
set -euo pipefail

mkdir -p out
MAX_JOBS=$(nproc)
echo "Running 42 simulations using up to ${MAX_JOBS} cores..."

TAUS=(3e3 5e3 1e4 2e4 3e4 5e4 1e5)
QS=(0.1 0.2 0.3 0.5 0.75 1.0)

for tau in "${TAUS[@]}"; do
    for q in "${QS[@]}"; do
        ./main "$tau" "$q" "out/tau${tau}_q${q}.csv" &
        if(( $(jobs -r | wc -l) >= MAX_JOBS )); then
            wait -n
        fi
    done
done

wait
echo "All 42 runs finished."