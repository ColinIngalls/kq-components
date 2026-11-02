#!/bin/bash
# all single-factor variants: factor i exponent multiplied by -1 or 0, plus the bracket sign
cd "$(dirname "$0")"
run() { echo "VAR := $1; BSIGN := $2;" > v_$3.m; cat grim_var.m >> v_$3.m; timeout 3600 magma v_$3.m < /dev/null 2>&1 | grep VARIANT; rm -f v_$3.m; }
k=0
run "[1,1,1,1,1,1,1,1]" 1 base &
run "[1,1,1,1,1,1,1,1]" -1 bs &
for i in 1 2 3 4 5 6 7 8; do for m in -1 0; do
  v=$(python3 -c "v=[1]*8; v[$i-1]=$m; print('[' + ','.join(map(str,v)) + ']')")
  run "$v" 1 f${i}_$m &
done; done
wait
