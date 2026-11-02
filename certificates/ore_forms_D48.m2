-- ore_forms_D48.m2: (a) D4: Ore conditions on Q == union of the two torsion cosets b1198, b1199?  (b) D8/D9: admissible orders.
load "ore_lib.m2";
S = QQ[q12, q13, q14, q23, q24, q34, t, s, a, u, v];
K = frac S;
Qg = take(gens K, 6);
brI = br -> (B := QQ[u, v, q12, q13, q14, q23, q24, q34, w]; f := map(B, S, {0,0,0,0,0,0,0,0,0,B_0,B_1});
    J := ideal apply(6, k -> f(numerator br#k) - B_(k+2) * f(denominator br#k)) + ideal(B_8*B_0*B_1 - 1);
    sub(eliminate({B_0, B_1, B_8}, J), S));
ex4 = hashTable {(1,3) => mono(S_6_K, {2,4}), (3,4) => mono(S_7_K, {1,2})};
rs = oreSearch(K, mkRels(K, Qg, ex4));
(ord, R, obs) = rs#0;
I = saturate(ideal unique flatten apply(obs, o -> apply(values o#1, c -> numerator c)), product take(gens S, 8));
IQ = eliminate({S_6, S_7}, I);
b1 = apply({1/u, v/u^2, u/v, 1, u, v}, x -> x_K); b2 = apply({-1/u, -v/u^2, u/v, -1, u, v}, x -> x_K);
U = intersect(brI b1, brI b2);
pr("D4 order " | toString ord | ": conditions == ideal(b1198) cap ideal(b1199)? " | toString(saturate(IQ, product take(gens S, 6)) == saturate(U, product take(gens S, 6))));
pr("  same for every admissible order? " | toString all(rs, r -> (I1 := saturate(ideal unique flatten apply(r#2, o -> apply(values o#1, c -> numerator c)), product take(gens S, 8));
     saturate(eliminate({S_6, S_7}, I1), product take(gens S, 6)) == saturate(U, product take(gens S, 6)))));
-- D8/D9 skeleton (any corrections of weights +-(e1-e2), 0 only add terms, so 0 admissible orders persists):
ex8 = hashTable {(1,2) => mono(S_6_K, {3,4}), (3,4) => npAdd(mono(S_7_K, {2,2}), mono(S_8_K, {1,1}))};
pr("D8/D9 skeleton (x2x1 = q12 x1x2 + t1 x3x4, x4x3 = q34 x3x4 + t2 x2^2 + t3 x1^2): admissible orders " | toString(#oreSearch(K, mkRels(K, Qg, ex8))));
