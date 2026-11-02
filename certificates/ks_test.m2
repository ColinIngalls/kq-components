-- validation: generic quantum polynomial ring (expect HH2_0 = 6 = rank of the q-family), D1 = F4 (expect 2 = 2)
load "ks_lib.m2";
pr = x -> (stderr << x << endl);
-- K_Q with parameters q (list of 6 in order 12,13,14,23,24,34): relations x_j x_i - q_ij x_i x_j
PAIRS = {{1,2},{1,3},{1,4},{2,3},{2,4},{3,4}};
KQrels = q -> apply(6, r -> {(1, PAIRS#r#1, PAIRS#r#0), (-q#r, PAIRS#r#0, PAIRS#r#1)});
S = QQ[p_1..p_6];
q0 = {2/3, 5/7, -3/11, 7/2, 11/13, -13/5};
R0 = relMatrix(QQ, KQrels q0);
dR = apply(6, k -> relMatrix(QQ, apply(6, r -> if r == k then {(-1, PAIRS#r#0, PAIRS#r#1)} else {})));
pr("K_Q generic: tangent " | toString tangentDim R0 | ", orbit " | toString orbitRank R0 | ", HH2_0 " | toString hh2 R0 | ", family rank " | toString familyRank(R0, dR));
-- D1 = F4: Q = (u, 1/u, u, v u^-4, u^2/v, v); x3x2 = q23 x2x3 + t x1^2, x4x3 = q34 x3x4 + s x1^2
U = frac(QQ[u, v, t, s]);
q = {u, 1/u, u, v/u^4, u^2/v, v};
rl = KQrels q; rl = replace(3, rl#3 | {(-t, 1, 1)}, rl); rl = replace(5, rl#5 | {(-s, 1, 1)}, rl);
pr ksCert("D1", relMatrix(U, rl), {3/2, 5/3, 2, 7});
pr ksCert("D1", relMatrix(U, rl), {-2/7, 11/3, -5, 3/4});
