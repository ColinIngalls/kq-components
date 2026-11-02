-- ore_forms_D7.m2: D7 = A3[x2; sigma], A3 = K<x1,x3,x4>/(x3x1 - q13 x1x3 - t1 x4^2, x4x1 - q14 x1x4 - t2 x3^2, x4x3 - q34 x3x4 - t3 x1^2).
needsPackage "AssociativeAlgebras";
pr = x -> (print x; stdio << flush);
-- 1. sigma: x2 x1 = q12 x1 x2, x2 x3 = q23^-1 x3 x2, x2 x4 = q24^-1 x4 x2 -> sigma = diag(q12, 1/q23, 1/q24) on (x1, x3, x4).
--    sigma preserves the relations iff each relation is sigma-homogeneous: lambda1 lambda3 = lambda4^2, lambda1 lambda4 = lambda3^2, lambda3 lambda4 = lambda1^2.
R = QQ[q12, q13, q14, q23, q24, q34, u, v];
lam = {q12, 1/q23, 1/q24};  -- (x1, x3, x4)
conds = {lam#0*lam#1 - lam#2^2, lam#0*lam#2 - lam#1^2, lam#1*lam#2 - lam#0^2};
pr("sigma conditions (generic q): " | toString apply(conds, c -> factor numerator c));
br = {1/u, v, 1/v, u, u, v};
pr("on the branch Q = " | toString br | ": " | toString apply(conds, c -> sub(c, {q12 => br#0, q23 => br#3, q24 => br#4})));
-- 2. Hilbert functions at random rational points
-- exact Hilbert function over QQ: dim A_d = n^d - rank span{ w1 r w2 }; relations = lists of (coef, word) with letters 0..n-1
hfLin = (n, rels, dmax) -> apply(dmax + 1, d -> (
    if d < 2 then n^d else (
        words := toList apply((n^d), k -> k);  -- word index = base-n number
        rows := flatten apply(rels, r -> flatten apply(d - 1, i -> apply(n^(d-2), m -> (
            pre := m // n^(d-2-i); post := m % n^(d-2-i);
            apply(r, ct -> (ct#0, pre * n^(d-i) + (ct#1) * n^(d-2-i) + post))))));
        M := mutableMatrix(QQ, #rows, n^d);
        for k from 0 to #rows - 1 do for ct in rows#k do M_(k, ct#1) = M_(k, ct#1) + ct#0;
        n^d - rank matrix M)));
-- letters: A3: x1 = 0, x3 = 1, x4 = 2; 2-letter word index a*n + b
A3rels = (a13, a14, a34, t1, t2, t3) -> {{(1, 1*3+0), (-a13, 0*3+1), (-t1, 2*3+2)}, {(1, 2*3+0), (-a14, 0*3+2), (-t2, 1*3+1)},
    {(1, 2*3+1), (-a34, 1*3+2), (-t3, 0*3+0)}};
-- D7: x1 = 0, x2 = 1, x3 = 2, x4 = 3
D7rels = (Q, t1, t2, t3) -> (w := (a, b) -> a*4 + b;
    {{(1, w(1,0)), (-Q#0, w(0,1))}, {(1, w(2,0)), (-Q#1, w(0,2)), (-t1, w(3,3))}, {(1, w(3,0)), (-Q#2, w(0,3)), (-t2, w(2,2))},
     {(1, w(2,1)), (-Q#3, w(1,2))}, {(1, w(3,1)), (-Q#4, w(1,3))}, {(1, w(3,2)), (-Q#5, w(2,3)), (-t3, w(0,0))}});
hf = (B, n) -> hfLin(B#0, B#1, n);
A3at = (a13, a14, a34, t1, t2, t3) -> (3, A3rels(a13, a14, a34, t1, t2, t3));
D7at = (Q, t1, t2, t3) -> (4, D7rels(Q, t1, t2, t3));
setRandomSeed 7;
rnd = () -> (r := 0; while r == 0 do r = random(-30, 30) / random(1, 13); r);
for k from 1 to 2 do (
    uu := rnd(); vv := rnd(); T := {rnd(), rnd(), rnd()};
    Q := {1/uu, vv, 1/vv, uu, uu, vv};
    pr("branch point u = " | toString uu | ", v = " | toString vv | ", t = " | toString T);
    pr("  A3 Hilbert function 0..6: " | toString hf(A3at(Q#1, Q#2, Q#5, T#0, T#1, T#2), 6) | "  (polynomial ring in 3 vars: 1,3,6,10,15,21,28)");
    pr("  D7 Hilbert function 0..5: " | toString hf(D7at(Q, T#0, T#1, T#2), 5) | "  (4 vars: 1,4,10,20,35,56)"));
-- A3 off the branch (q13, q14, q34 random): does A3 itself need the branch conditions?
for k from 1 to 2 do (
    a := {rnd(), rnd(), rnd()}; T := {rnd(), rnd(), rnd()};
    pr("A3 at random (q13, q14, q34) = " | toString a | ": HF 0..5 " | toString hf(A3at(a#0, a#1, a#2, T#0, T#1, T#2), 5)));
-- A3 with q13 q14 = 1 but q34 != q13, and with q34 = q13 but q13 q14 != 1
a = rnd(); b = rnd(); T = {rnd(), rnd(), rnd()};
pr("A3 with q13 q14 = 1, q34 random: HF 0..5 " | toString hf(A3at(a, 1/a, b, T#0, T#1, T#2), 5));
pr("A3 with q34 = q13, q14 random:   HF 0..5 " | toString hf(A3at(a, b, a, T#0, T#1, T#2), 5));
-- 3. point scheme of A3: relations f_k = sum_j M_kj(x) x_j (right factor x_j); Gamma = V(det M) in P^2.
P = QQ[u, v, t1, t2, t3][y1, y3, y4];
-- relation rows over the right factor (x1, x3, x4): left letter * right letter
--   x3x1 - v x1x3 - t1 x4x4 ; x4x1 - (1/v) x1x4 - t2 x3x3 ; x4x3 - v x3x4 - t3 x1x1   (multiplied through by v where needed)
M = matrix {{y3, -v*y1, -t1*y4}, {v*y4, -t2*v*y3, -y1}, {-t3*y1, y4, -v*y3}};
-- check: row k times (x1, x3, x4)^T gives relation k (with commuting placeholders: left variable in M, right in the vector)
dM = det M;
pr("point scheme of A3 on the branch: det M = " | toString dM);
-- smoothness at random points of (u, v, t)
for k from 1 to 3 do (
    vals := {rnd(), rnd(), rnd(), rnd(), rnd()};
    Pz := QQ[y1, y3, y4]; f := (map(Pz, P, vals | gens Pz)) dM;
    sing := saturate(ideal(f) + ideal jacobian ideal f, ideal gens Pz);
    pr("  at (u, v, t1, t2, t3) = " | toString vals | ": cubic singular locus empty? " | toString(sing == ideal(1_Pz))));
