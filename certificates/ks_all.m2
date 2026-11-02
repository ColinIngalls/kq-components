-- ks_all.m2: exact Kodaira-Spencer (tangent-space) certificate for every family of the paper's Tables (families meeting
-- f(T) in dimension >= 3, and D1-D6; D7, D8 are in ks_D78.m2, ks_D7z.m2).  At two rational points of each family:
-- HH2_0 (tangent space of {rank [RV;VR] <= 44} modulo the GL4-orbit) = rank of the parameter derivatives modulo the orbit
-- => the family is dense in a component of the moduli space, which is smooth there.  Expected output: "COMPONENT" 2x per family.
load "ks_lib.m2";
pr = x -> (stderr << x << endl);
PAIRS = {{1,2},{1,3},{1,4},{2,3},{2,4},{3,4}};
-- K_Q: relation r (pair (i,j)) is x_j x_i - q_ij x_i x_j; add(r, terms) appends terms (coef, k, l) = coef x_k x_l
KQrels = q -> apply(6, r -> {(1, PAIRS#r#1, PAIRS#r#0), (-q#r, PAIRS#r#0, PAIRS#r#1)});
add = (rl, r, tms) -> replace(r, rl#r | tms, rl);
fam = (name, U, q, extra, pts) -> (rl := KQrels q; scan(pairs extra, e -> rl = add(rl, e#0, e#1));
    R := relMatrix(U, rl); scan(pts, pt -> pr ksCert(name, R, pt)));
U = frac(QQ[a, b, c, d, t, s, w]);
-- dim(C cap f(T)) = 4, 3
fam("F1", U, {a, b^2/a, b, c, d, 1/d}, hashTable {3 => {(-t, 4, 4)}}, {{2/3, 5/7, 3, -4/5, 2, 0, 0}, {-3, 7/2, 5/9, 11, -1/4, 0, 0}});
fam("F2", U, {a, d, b, 1/(d*b*c), c, b*c}, hashTable {0 => {(-t, 3, 4)}}, {{2/3, 5/7, 3, -4/5, 2, 0, 0}, {-3, 7/2, 5/9, 11, -1/4, 0, 0}});
fam("F3-", U, {a, 1/a, -1, b, c, 1/c}, hashTable {3 => {(-t, 4, 4), (-s, 1, 1)}}, {{2/3, 5/7, 3, 0, 2, 7, 0}, {-3, 7/2, 5/9, 0, -1/4, 3/5, 0}});
fam("G", U, {a, 1/a, 1, b, c, 1/c}, hashTable {3 => {(-t, 4, 4), (-w, 1, 4), (-s, 1, 1)}}, {{2/3, 5/7, 3, 0, 2, 7, -3/2}, {-3, 7/2, 5/9, 0, -1/4, 3/5, 4}});
-- dim 2: D1-D6 (u = a, v = b)
P2 = {{3/2, 5/3, 0, 0, 2, 7, 0}, {-2/7, 11/3, 0, 0, -5, 3/4, 0}};
fam("D1", U, {a, 1/a, a, b/a^4, a^2/b, b}, hashTable {3 => {(-t, 1, 1)}, 5 => {(-s, 1, 1)}}, P2);
fam("D2", U, {a, a^6*b, 1/(a^6*b), a, a^-3, b}, hashTable {1 => {(-t, 2, 2)}, 5 => {(-s, 1, 1)}}, P2);
fam("D3", U, {a^2*b^2, 1/(a*b), a*b, a^-5*b^-4, a, b}, hashTable {3 => {(-t, 1, 4)}, 5 => {(-s, 1, 1)}}, P2);
fam("D4+", U, {1/a, b/a^2, a/b, 1, a, b}, hashTable {1 => {(-t, 2, 4)}, 5 => {(-s, 1, 2)}}, P2);
fam("D4-", U, {-1/a, -b/a^2, a/b, -1, a, b}, hashTable {1 => {(-t, 2, 4)}, 5 => {(-s, 1, 2)}}, P2);
fam("D5", U, {a^-2, b/a^3, a^3/b, a, a^3, b}, hashTable {1 => {(-t, 2, 4)}, 5 => {(-s, 1, 1)}}, P2);
C6p = (a^2*b + 1)/(a*b^2*(a^2*b - 1)); C6m = -1/(a*b^2);
fam("D6(q12=v)", U, {b, a, 1/a, 1/(a*b^2), a, b}, hashTable {0 => {(-t, 4, 4)}, 5 => {(-s, 1, 1)}, 3 => {(-C6p*t*s, 1, 4)}}, P2);
fam("D6(q12=-v)", U, {-b, a, 1/a, 1/(a*b^2), a, b}, hashTable {0 => {(-t, 4, 4)}, 5 => {(-s, 1, 1)}, 3 => {(-C6m*t*s, 1, 4)}}, P2);
