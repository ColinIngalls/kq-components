-- ore_forms.m2: Ore forms of D1-D7, with GENERIC q's (conditions on Q) and on the branch.
load "ore_lib.m2";
S = QQ[q12, q13, q14, q23, q24, q34, t, s, C, u, v];
K = frac S;
Qg = {q12, q13, q14, q23, q24, q34} / (x -> x_K);
-- families: name, extra terms (relations of the table), branch parametrisation (list of 6 elements of K)
fams = {
  ("D1", hashTable {(2,3) => mono(t_K, {1,1}), (3,4) => mono(s_K, {1,1})}, {u, 1/u, u, v/u^4, u^2/v, v}),
  ("D2", hashTable {(1,3) => mono(t_K, {2,2}), (3,4) => mono(s_K, {1,1})}, {u, u^6*v, 1/(u^6*v), u, u^-3, v}),
  ("D3", hashTable {(2,3) => mono(t_K, {1,4}), (3,4) => mono(s_K, {1,1})}, {u^2*v^2, 1/(u*v), u*v, u^-5*v^-4, u, v}),
  ("D4+", hashTable {(1,3) => mono(t_K, {2,4}), (3,4) => mono(s_K, {1,2})}, {1/u, v/u^2, u/v, 1, u, v}),
  ("D4-", hashTable {(1,3) => mono(t_K, {2,4}), (3,4) => mono(s_K, {1,2})}, {-1/u, -v/u^2, u/v, -1, u, v}),
  ("D5", hashTable {(1,3) => mono(t_K, {2,4}), (3,4) => mono(s_K, {1,1})}, {u^-2, v/u^3, u^3/v, u, u^3, v}),
  ("D6", hashTable {(1,2) => mono(t_K, {4,4}), (3,4) => mono(s_K, {1,1}), (2,3) => mono(C_K*t_K*s_K, {1,4})}, {v, u, 1/u, 1/(u*v^2), u, v}),
  ("D7", hashTable {(1,3) => mono(t_K, {4,4}), (1,4) => mono(s_K, {3,3}), (3,4) => mono(C_K, {1,1})}, {1/u, v, 1/v, u, u, v})
};
-- D7: t1 = t, t2 = s, t3 = C (renamed)
-- ideal of the closure of the branch in the q-torus (q's only), saturated by the q's
brIdeal = br -> (B := QQ[u, v, q12, q13, q14, q23, q24, q34, w];
    J := ideal apply(6, k -> (map(B, S, {0,0,0,0,0,0,0,0,0,B_0,B_1}))(numerator br#k) - B_(k+2) * (map(B, S, {0,0,0,0,0,0,0,0,0,B_0,B_1}))(denominator br#k)) + ideal(B_8*B_0*B_1 - 1);
    E := eliminate({B_0, B_1, B_8}, J);
    sub(E, S));
for F in fams do (
    (nm, ex, br) := F;
    br = apply(br, x -> x_K);
    pr("==== " | nm | "  branch Q = " | toString br);
    res := oreSearch(K, mkRels(K, Qg, ex));
    pr("admissible orders (generic q): " | toString(#res));
    for r in res do (
        (ord, R, obs) := r;
        conds := unique flatten apply(obs, o -> apply(values o#1, c -> numerator c));
        Ic := if #conds == 0 then ideal(0_S) else ideal conds;
        -- conditions on Q: saturate by t s q's, eliminate t, s (C kept for D6)
        Isat := saturate(Ic, product take(gens S, 8));
        IQ := eliminate({S_6, S_7}, Isat);
        -- on the branch: substitute
        subBr := map(K, K, br | {t_K, s_K, C_K, u_K, v_K});
        onBr := apply(conds, c -> subBr(c_K));
        pr("order x" | demark(" < x", apply(ord, toString)) | ": " | toString(#obs) | " nonresolving overlaps; conditions on Q (sat, t s eliminated): "
            | toString flatten entries mingens IQ);
        pr("   on the branch: conditions vanish? " | toString all(onBr, c -> c == 0) | "   remaining: " | toString unique apply(select(onBr, c -> c != 0), c -> factor numerator c));
        pr("   conditions on Q == ideal of the branch closure (in the q-torus)? " | toString(saturate(eliminate({S_8}, IQ), product take(gens S, 6)) == brIdeal br));
        printOre(ord, R)));
