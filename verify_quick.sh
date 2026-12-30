#!/bin/bash
# Fast exact checks (Python 3 + Macaulay2, no Magma; three checks also need SymPy 1.14), a few minutes in total.  Run from the top directory.
# Each check prints PASS or FAIL; the script exits non-zero if any check fails.
# Some scripts rewrite their output files (M2 versions format rationals differently), so everything runs in a
# temporary copy of the repository and the checkout is left untouched.
SRC="$(cd "$(dirname "$0")" && pwd)"; WORK=$(mktemp -d); trap 'rm -rf "$WORK"' EXIT
cp -r "$SRC"/. "$WORK"/ && rm -rf "$WORK/.git"; cd "$WORK"; fails=0; n=0
check() {   # check NAME EXPECTED-REGEX COMMAND...
  local name=$1 want=$2; shift 2; n=$((n+1))
  local out; out=$("$@" 2>&1)
  if echo "$out" | grep -Eq "$want"; then echo "PASS $n  $name"; else echo "FAIL $n  $name"; echo "$out" | tail -5; fails=$((fails+1)); fi
}
check "strata: 2105 strata; by codim 0,2,3,4,5,6: 1 18 21 162 360 1543 (Table 1)" \
  "branches per codim \[1, 18, 21, 162, 360, 1543\]" bash -c "cd strata && python3 strata.py > /dev/null && python3 strata_table.py"
check "Table 2 (supports up to S4 by codim): 1 2 4 10 21 29" "total \[1, 2, 4, 10, 21, 29\]" bash -c "cd strata && python3 strata_table.py"
check "Prop 6.1: every family a component (24 COMPONENT verdicts)" "^24$" \
  bash -c "cd certificates && M2 --script ks_all.m2 2>&1 | grep -c COMPONENT"
check "Prop 6.1 / 7.7.1: D7 and D8 components at two rational points each" "^4$" \
  bash -c "cd certificates && M2 --script ks_D78.m2 2>&1 | grep -c 'COMPONENT'"
check "Rem 7.7.4: D8 over Q(s), Hilbert function 1,4,10,20,35,56 at three points" "^3$" \
  bash -c "cd families && M2 --script d8_family.m2 2>&1 | grep -c '{1, 4, 10, 20, 35, 56}  (want'"
check "Independent check (not used in the paper): class b1193, exact at a rational point: 3 components, fibre dims 6,5,5" "^6 5 5 $" \
  bash -c "cd kuranishi/exact && M2 --script b1193_qq.m2 2>&1 | grep '^COMP fibre dim' | awk '{printf \"%s \", \$4}'"
check "Lemma 5.2.1: corrected Lemma 3.7 is a homotopy, exact over Z[q^+-1] (n = 4, degree <= 2)" "0 fail" \
  bash -c "cd strata/grimfix && python3 homotopy_exact.py 4 2 corrected"
check "Rem 5.2.3: printed Lemma 3.7 is not (n = 2)" "[1-9][0-9]* fail" \
  bash -c "cd strata/grimfix && python3 homotopy_exact.py 2 3 printed"
check "Thm 5.2.2: closed form Q' = mechanical composition, all 2916 HH2 basis pairs" "brackets identical: 2916 of 2916" \
  bash -c "cd strata/grimfix && python3 closedform.py"
check "Thm 5.2.2: corrected Thm 3.9 vs exact ranks and joint spans (mod p; exact run: strata/logs/gc_*.log)" \
  "pairs agree 19674 disagree 0 \| joint spans agree 18602 disagree 0" bash -c "cd strata/grimfix && python3 -c 'import harness as H, corrected as C; H.test(C.coef, \"corrected\")'"
check "Thm 5.2.2: logged exact Magma run of grim_corrected.m: 19674 + 18602 agree, 0 disagree" "^19674 18602 0$" \
  bash -c "cd strata/logs && a=\$(grep -h GRIMCORRDONE gc_*.log | sed 's/.*agree=\([0-9]*\).*disagree=\([0-9]*\)/\1 \2/' | awk '{s+=\$1; d+=\$2} END{print s, d}'); w=\$(grep -h JOINTSPANS gc_*.log | sed 's/.*agree=\([0-9]*\).*disagree=\([0-9]*\)/\1 \2/' | awk '{s+=\$1; d+=\$2} END{print s, d}'); set -- \$a \$w; echo \$1 \$3 \$((\$2+\$4))"
check "Prop 5.3.1 / Thm 5.3.2: corrected bracket = -pi_Q{,} on every locus up to signs, mu-rescaled; = -Schouten at Q = 1 (exact, Z[q])" \
  "'Q1 ok': 6120.*'U1 ok': 6120, 'U2 ok': 6120" bash -c "cd strata/grimfix && python3 universal_check.py | grep -v FAIL | tail -1"
check "Thm 5.3.2: diagonal rescaling exists, exact over the stratum fields (sample: strata 40-60; all 2105 in logs/gauge0_exact_*)" \
  "diagonal rescaling exists on 21 of 21" bash -c "cd strata/grimfix && LO=40 HI=60 python3 exact_gauge0.py | tail -1"
check "Independent check (not used in the paper): the two cosets of D4 are not related by a permutation" "0 of 24 x 4 tests" \
  bash -c "cd strata/d4cosets && python3 d4_perm.py"
check "Prop 4.1: branches.json: 2105 records, 203 with rho = 0, 1902 with rho != 0" "^2105 203 1902$" \
  python3 -c 'import json; B = json.load(open("strata/branches.json")); n = sum(any(b["rho"]) for b in B); print(len(B), len(B) - n, n)'
check "Rem 5.2.3: Lemma 3.7 as literally printed (1 < k <= l) is not a homotopy (n = 2)" "[1-9][0-9]* fail" \
  bash -c "cd strata/grimfix && python3 homotopy_exact.py 2 3 literal"
check "Thm 5.3.2: signs solvable with the signs of the E_ij fixed (sample: strata 40-60)" "'solvable with E_ij fixed': 21" \
  bash -c "cd strata/grimfix && LO=40 HI=60 python3 signs.py | tail -1"
check "Prop 5.4.2: logged exact Magma run of t6_flat.m: naive family flat on 11 of the 65 unobstructed strata" \
  "T6STRATA 76 obstructed\(flat,notflat\)=0 11 unobstructed\(flat,notflat\)=11 54" cat strata/logs/t6_flat.log
check "Rem 7.7.4: D8 with t1, t2, t3 free has degree-three rank 44; specialises to the printed relations" "^2$" \
  bash -c "cd families && M2 --script d8_free.m2 2>&1 | grep -Ec '= 44  \(want 44\)|that differ \(0-based\): \{\}'"
check "Table 8: 13 orbits, 162 strata of dimension two = branches.json; components column (Thm 7.1.2)" \
  "TABLE8 strata of codimension 4: 162, covered 162, orbits 13.*ALL OK" bash -c "cd strata && python3 table8.py"
check "App. B: tangent cone quadrics from the rank condition = ideal K (mod p, 18 strata)" "^18 0$" \
  bash -c "cd code_for_repo && python3 cone.py | awk '{n=\$(NF-4)+0; split(\$0,a,\"computed: \"); if (a[2]==\"(\" n \", \" n \")\") g++; else b++} END{print g+0, b+0}'"
check "App. B: on B' the pair lifts to order 2, not 3; lifts when alpha + beta = 0 (mod p)" "^2$" \
  bash -c "cd code_for_repo && python3 order3.py | grep -Ec '^P, q12=1 g\+h obstructed at order 3$|^P with B=-A, g\+h: lifts to order 3$'"
check "§5.5: 585 cases: 165 obstructed, 372 flat, 48 not flat = 24 (D6) + 12 (D8) + 12 (B')" "^3$" \
  bash -c "cd strata && python3 analyse1.py | grep -Ec \"^cases .*: 585$|^SPLIT48 .*'D6': 24, 'D8': 12}$|^pairs g != d .*'obstructed': 45, 'unobstructed flat': 168, 'unobstructed not flat': 48}$\""
if python3 -c 'import sympy, sys; sys.exit(sympy.__version__ != "1.14.0")' 2>/dev/null; then
  check "Table 5: tangent space, orbit and parameter derivatives of every family (review script, exact)" \
    "All selected checks passed" bash -c "cd code_for_repo && python3 ingalls_nookala_checks.py --families"
  check "Table 8 / Lemma 7.4.5: 244 rank-four sets, 162 cosets, cubic overlaps (independent script, exact)" \
    "Cubic overlap identities verified" bash -c "cd code_for_repo && python3 Codim4_checks.py"
  check "Prop 7.5.1, Lemmas 7.3.3, 7.4.4, 7.4.5: computations done by hand in the paper (exact)" \
    "^HANDCHECKS 28 of 28: ALL OK$" bash -c "cd code_for_repo && python3 hand_checks.py"
else echo "SKIP     Table 5, Codim4_checks and hand_checks (code_for_repo): need SymPy 1.14.0"; fi
echo "$((n-fails)) of $n checks pass"
exit $fails
