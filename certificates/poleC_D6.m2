-- poleC_D6.m2: D6 = T6 corrected family.  Flatness of
--   x2x1 = q12 x1x2 + t x4^2,  x4x3 = q34 x3x4 + s x1^2,  x3x2 = q23 x2x3 + C t s x1x4  (others q-commute)
-- is EXACTLY the resolution of the overlaps in the order x1 < x3 < x4 < x2 (all relations triangular; diamond lemma),
-- so the Ore conditions below are flatness conditions, not just sufficient ones.
load "ore_lib.m2";
S = QQ[t, s, C, u, v, e];
K = frac S;
-- order used (admissible, see ore_forms.log)
ORD = {1, 3, 4, 2};
condsFor = (Q, ex) -> (R := oreRules(mkRels(K, Q, ex), ORD); obs := oreOverlaps(K, R, ORD);
    unique flatten apply(obs, o -> apply(values o#1, c -> numerator c)));
exT6 = hashTable {(1,2) => mono(S_0_K, {4,4}), (3,4) => mono(S_1_K, {1,1}), (2,3) => mono(S_2_K*S_0_K*S_1_K, {1,4})};
for sg in {1, -1} do (
    Q := apply({sg*v, u, 1/u, 1/(u*v^2), u, v}, x -> x_K);
    pr("==== coset " | (if sg == 1 then "+v (b0025)" else "-v (b0026)") | ": Q = " | toString Q);
    cs := condsFor(Q, exT6);
    I := saturate(ideal cs, S_0*S_1*S_3*S_4);
    pr("flatness ideal in Q[C,u,v] (t, s, u, v != 0 saturated): " | toString flatten entries mingens I);
    -- naive pair (C = 0)
    I0 := saturate(ideal apply(cs, f -> sub(f, {S_2 => 0})), S_0*S_1*S_3*S_4);
    pr("naive pair (C = 0) flat exactly on: " | toString flatten entries mingens I0);
    -- liveness of weights at points of the branch: first-order test, a single term e*word added to K_Q
    live := (w, ij) -> (cs1 := condsFor(Q, hashTable {ij => mono(S_5_K, w)}); J := ideal(0_S) + ideal apply(cs1, f -> diff(S_5, f));
        flatten entries mingens saturate(J, S_3*S_4));
    pr("  live condition for gamma1 = (-1,-1,1,1) (x3x4 in r12): " | toString live({3,4}, (1,2)));
    pr("  live condition for w = (1,-1,-1,1) (x1x4 in r23): " | toString live({1,4}, (2,3)));
    pr("  live condition for g = (-1,-1,0,2) (x4^2 in r12): " | toString live({4,4}, (1,2)));
    pr("  live condition for d = (2,0,-1,-1) (x1^2 in r34): " | toString live({1,1}, (3,4)));
    );
