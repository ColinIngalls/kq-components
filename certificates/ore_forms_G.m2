-- ore_forms_G.m2: F1 / G / F3+- = K_q[x1,x4][x2;s][x3;s,d] with d(x2) = t x4^2 + u x1x4 + s x1^2 (generic Q):
-- Ore conditions on Q for each support of d, and their decomposition.
load "ore_lib.m2";
S = QQ[q12, q13, q14, q23, q24, q34, t, u, s];
K = frac S;
Qg = take(gens K, 6);
ORD = {1, 4, 2, 3};
for sup in {{1,0,0}, {0,1,0}, {0,0,1}, {1,0,1}, {1,1,0}, {0,1,1}, {1,1,1}} do (
    f := new HashTable;
    if sup#0 == 1 then f = npAdd(f, mono(S_6_K, {4,4}));
    if sup#1 == 1 then f = npAdd(f, mono(S_7_K, {1,4}));
    if sup#2 == 1 then f = npAdd(f, mono(S_8_K, {1,1}));
    R := oreRules(mkRels(K, Qg, hashTable {(2,3) => f}), ORD);
    obs := oreOverlaps(K, R, ORD);
    I := ideal(0_S) + ideal unique flatten apply(obs, o -> apply(values o#1, c -> numerator c));
    I = saturate(I, product take(gens S, 9));
    IQ := eliminate({S_6, S_7, S_8}, I);
    mp := minimalPrimes IQ;
    pr("support (t x4^2, u x1x4, s x1^2) = " | toString sup | ": Q-locus components:");
    for P in mp do pr("   dim " | toString(dim P - 0) | " (in Q-space of dim 6): " | toString flatten entries mingens P));
