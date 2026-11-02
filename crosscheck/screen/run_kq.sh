#!/bin/bash
# Nookala §3: run kqscreen.m2 on all 91 maximal families (8 at a time, 2 h each, 16 GB cap)
cd "$(dirname "$0")"; mkdir -p logs
seq 0 90 | xargs -P 8 -I{} bash -c 'ulimit -v 16000000; timeout 7200 M2 --script kqscreen.m2 {} > logs/f{}.log 2>&1; echo "EXIT $?" >> logs/f{}.log'
echo ALLDONE > logs/ALLDONE
