-- ks_lib.m2 (2026-11-02): exact Kodaira-Spencer / tangent-space certificate for quadratic algebras on 4 generators.
-- Relations: a 6 x 16 matrix over QQ (or any field), column 4*(i-1)+(j-1) = coefficient of x_i x_j.
-- Near a Koszul AS-regular A, the moduli of quadratic AS-regular algebras is the locus in Gr(6, V(x)V) where
-- rank [R(x)V ; V(x)R] <= 44, modulo GL(V).  At a point P:
--   tangentDim(R)  = dim T_P {rank <= 44}  (first order: Lt * M1 * K = 0, Lt = left kernel, K = right kernel of M0)
--   orbitRank(R)   = dim of the tangent to the GL(V)-orbit
--   hh2(R)         = tangentDim - orbitRank  (= dim HH^2(A)_0 when the scheme structure is the Grassmannian one)
--   familyRank(R, dRs) = rank of the parameter derivatives dR/dp_i modulo the orbit tangent (and modulo R).
-- If familyRank == hh2 at a point of a family, the family is dense in an irreducible component, and the moduli space is
-- smooth there (exact).  A smooth point is all that is asserted.
n = 4;
numParams = infinity;  -- set to k if only the first k variables of the family are parameters
w3 = (a, b, c) -> 16*a + 4*b + c;          -- 0-based letters
bigM = R -> (F := ring R;                    -- 48 x 64: rows r (x) x_k, then x_k (x) r
    M := mutableMatrix(F, 48, 64);
    for r from 0 to 5 do for ij from 0 to 15 do (cf := R_(r, ij); if cf != 0 then (i := ij // 4; j := ij % 4;
        for k from 0 to 3 do (M_(4*r + k, w3(i, j, k)) = M_(4*r + k, w3(i, j, k)) + cf;
                              M_(24 + 4*r + k, w3(k, i, j)) = M_(24 + 4*r + k, w3(k, i, j)) + cf)));
    matrix M);
-- coordinates on Hom(R, V(x)V/R): R' = X * Cm, X a 6 x 10 matrix
complementOf = R -> (F := ring R; Id := id_(F^16); cols := {}; cur := R;
    for k from 0 to 15 do if rank(cur || Id^{k}) > rank cur then (cols = append(cols, k); cur = cur || Id^{k});
    Id^cols);
-- class of a 6 x 16 matrix D in Hom(R, V(x)V/R), as a vector of length 60 (the Cm-components of each row)
homClass = (R, Cm, D) -> (B := R || Cm; Bi := inverse B; Y := D * Bi; flatten entries Y_{6..15});
tangentDim = R -> (F := ring R; M0 := bigM R;
    if rank M0 != 44 then error("rank [RV; VR] = " | toString rank M0 | ", not 44");
    K := gens ker M0; Lt := transpose gens ker transpose M0;
    Cm := complementOf R;
    -- linear map X -> Lt * M1(X * Cm) * K, X ranging over the 60 basis matrices
    cols := apply(60, e -> (X := mutableMatrix(F, 6, 10); X_(e // 10, e % 10) = 1;
        flatten entries (Lt * bigM(matrix X * Cm) * K)));
    60 - rank transpose matrix cols);
-- d/de of R under x_a -> x_a + e x_b, i.e. R (g (x) 1 + 1 (x) g) with g = E_{ab}
actDer = (R, a, b) -> (F := ring R; D := mutableMatrix(F, 6, 16);
    for r from 0 to 5 do for ij from 0 to 15 do (cf := R_(r, ij); if cf != 0 then (i := ij // 4; j := ij % 4;
        if i == a then D_(r, 4*b + j) = D_(r, 4*b + j) + cf;
        if j == a then D_(r, 4*i + b) = D_(r, 4*i + b) + cf));
    matrix D);
orbitVecs = R -> (Cm := complementOf R; flatten apply(4, a -> apply(4, b -> homClass(R, Cm, actDer(R, a, b)))));
orbitRank = R -> rank matrix orbitVecs R;
hh2 = R -> tangentDim R - orbitRank R;
familyRank = (R, dRs) -> (Cm := complementOf R; O := orbitVecs R;
    rank matrix(O | apply(dRs, D -> homClass(R, Cm, D))) - rank matrix O);
-- helper: relations given as a list of 6 lists of (coef, i, j) with 1-based letters
relMatrix = (F, rels) -> (M := mutableMatrix(F, 6, 16);
    for r from 0 to 5 do for t in rels#r do M_(r, 4*(t#1 - 1) + t#2 - 1) = M_(r, 4*(t#1 - 1) + t#2 - 1) + t#0;
    matrix M);
-- symbolic family: Rs = 6 x 16 matrix over frac(QQ[params]); pt = list of rational values.
-- Returns (R at pt, list of dR/dparam_i at pt), exactly.
evalFamily = (Rs, pt) -> evalFamilyF(Rs, pt, QQ);
-- same with the values in a field Kf (e.g. toField(QQ[z]/(z^2+z+1)) when the family is defined over it)
evalFamilyF = (Rs, pt, Kf) -> (U := ring Rs; A := ring numerator 1_U; vs := gens A;
    ev := f -> (sub(numerator f, matrix{pt}) / sub(denominator f, matrix{pt}));
    dfr := (v, f) -> (nu := numerator f; de := denominator f; (diff(v, nu) * de - nu * diff(v, de)) / de^2);
    R := matrix apply(6, r -> apply(16, k -> lift(ev(Rs_(r, k)), Kf)));
    if #pt > numParams then vs = take(vs, numParams);   -- trailing variables = constants (e.g. a root of unity)
    dRs := apply(vs, v -> matrix apply(6, r -> apply(16, k -> lift(ev(dfr(v, Rs_(r, k))), Kf))));
    (R, dRs));
-- full certificate line for a family at a point
ksCert = (name, Rs, pt) -> ksCertF(name, Rs, pt, QQ);
ksCertF = (name, Rs, pt, Kf) -> (P := evalFamilyF(Rs, pt, Kf); R := P#0;
    t := tangentDim R; o := orbitRank R; f := familyRank(R, P#1);
    "KS " | name | " at " | toString pt | ": tangent " | toString t | ", orbit " | toString o | ", HH2_0 " | toString(t - o) |
    ", family rank " | toString f | (if f == t - o then "  => COMPONENT, smooth point" else "  => not certified"));
