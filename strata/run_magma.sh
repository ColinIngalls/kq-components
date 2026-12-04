#!/bin/bash
# Run one of the per-branch Magma scripts on all branches, in 8 chunks in parallel (as for the logs in logs/).
#   ./run_magma.sh hh2_check hh2    -> logs/hh2_0.log .. hh2_7.log   (2105 branches, 264 per chunk)
#   ./run_magma.sh task1 t1 ; ./run_magma.sh task1w t1w ; ./run_magma.sh grim gr ; ./run_magma.sh grim_corrected gc  (both need logs/t1_*.log, t1w_*.log)
#   ./run_magma.sh flat fl <number of tests>   (flat.m iterates over TESTS of flat_tests.m)
# Each chunk takes minutes to a few hours; total memory is small.
cd "$(dirname "$0")"; mkdir -p logs
S=$1; P=$2; N=${3:-2105}; C=$(( (N + 7) / 8 ))
for k in 0 1 2 3 4 5 6 7; do
  lo=$(( k * C + 1 )); hi=$(( (k + 1) * C ))
  magma LO:=$lo HI:=$hi $S.m < /dev/null > logs/${P}_$k.log 2>&1 &
done
wait
