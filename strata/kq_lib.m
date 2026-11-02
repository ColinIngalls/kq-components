// kq_lib.m (2026-10-29): K_Q = k<x1..x4>/(x_j x_i - q_ij x_i x_j, i<j) at an exact point Q over a field F.
// Degree-3 tangent space Z (as ell22/so1029/so_lib.m: sigma_s S3(phi) in rowspace S3), its weight decomposition,
// HH2_gamma = Z_gamma / (Hom(R,R) + B)_gamma, and the order-2 machinery (q, beta mod B^3 = im A0).
D := 4; NRel := 6; nU := 96;
PAIRS := [[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]];
w2 := func< a, b | (a-1)*D + b >;
w3 := func< a, b, cc | ((a-1)*D + (b-1))*D + cc >;
// weight of coordinate u = (row r = pair (i,j), monomial x_a x_b)
WT := [ [ (k eq a select 1 else 0) + (k eq b select 1 else 0) - (k eq PAIRS[r][1] select 1 else 0) - (k eq PAIRS[r][2] select 1 else 0) : k in [1..4] ]
        where a := (m-1) div 4 + 1 where b := (m-1) mod 4 + 1 where r := (u-1) div 16 + 1 where m := (u-1) mod 16 + 1 : u in [1..96] ];
function KQRows(F, q)
    rr := [];
    for r in [1..6] do i := PAIRS[r][1]; j := PAIRS[r][2];
        v := [ F!0 : k in [1..16] ]; v[w2(j, i)] := 1; v[w2(i, j)] := -q[r]; Append(~rr, v);
    end for;
    return rr;
end function;
function BuildS3(F, rows)
    S := ZeroMatrix(F, 2*NRel*D, D^3); row := 0;
    for i in [1..NRel] do for cc in [1..D] do
        row +:= 1;
        for a, b in [1..D] do if rows[i][w2(a, b)] ne 0 then S[row, w3(a, b, cc)] +:= rows[i][w2(a, b)]; end if; end for;
    end for; end for;
    for i in [1..NRel] do for a in [1..D] do
        row +:= 1;
        for b, cc in [1..D] do if rows[i][w2(b, cc)] ne 0 then S[row, w3(a, b, cc)] +:= rows[i][w2(b, cc)]; end if; end for;
    end for; end for;
    return S;
end function;
toRows := func< v | [ [ v[(i-1)*D^2 + j] : j in [1..D^2] ] : i in [1..NRel] ] >;
Flat := func< F, M | Matrix(F, 1, Nrows(M)*Ncols(M), &cat[ Eltseq(M[i]) : i in [1..Nrows(M)] ]) >;
unitv := function(F, u) v := [ F!0 : j in [1..nU] ]; v[u] := 1; return v; end function;
// all the point data
function Setup(F, rr)
    S3 := BuildS3(F, rr);
    L3 := KernelMatrix(Transpose(S3)); Syz := KernelMatrix(S3);
    SyzS3 := [ Syz * BuildS3(F, toRows(unitv(F, u))) : u in [1..nU] ];
    Mc := ZeroMatrix(F, nU, Nrows(Syz) * Nrows(L3));
    for u in [1..nU] do InsertBlock(~Mc, Flat(F, SyzS3[u] * Transpose(L3)), u, 1); end for;
    zero16 := [ F!0 : j in [1..D^2] ];
    HomRR := [ &cat[ k eq i select rr[j] else zero16 : k in [1..NRel] ] : i, j in [1..NRel] ];
    Bv := [];
    for p, q in [1..D] do
        phis := [];
        for i in [1..NRel] do
            ph := zero16;
            for a, b in [1..D] do
                cf := rr[i][w2(a, b)];
                if cf eq 0 then continue; end if;
                if a eq q then ph[w2(p, b)] +:= cf; end if;
                if b eq q then ph[w2(a, p)] +:= cf; end if;
            end for;
            Append(~phis, ph);
        end for;
        Append(~Bv, &cat phis);
    end for;
    return S3, L3, Syz, SyzS3, Mc, HomRR cat Bv;
end function;
// weight-gamma part: basis of Z_gamma (as nU-vectors), rank of H0_gamma, and a basis of a complement (= HH2_gamma reps)
function WeightPart(F, Mc, H0, g)
    U := [ u : u in [1..nU] | WT[u] eq g ];
    if #U eq 0 then return [], 0, []; end if;
    Mg := Matrix(F, #U, Ncols(Mc), &cat[ Eltseq(Mc[u]) : u in U ]);
    K := KernelMatrix(Mg);
    Zg := [ [ F!0 : j in [1..nU] ] : i in [1..Nrows(K)] ];
    for i in [1..Nrows(K)] do for k in [1..#U] do Zg[i][U[k]] := K[i, k]; end for; end for;
    H0g := [ v : v in H0 | not IsZero(Vector(F, v)) and forall{ u : u in [1..nU] | v[u] eq 0 or WT[u] eq g } ];
    rH := #H0g eq 0 select 0 else Rank(Matrix(F, #H0g, nU, &cat H0g));
    // complement of H0g in Zg
    reps := []; M := #H0g eq 0 select ZeroMatrix(F, 0, nU) else Matrix(F, #H0g, nU, &cat H0g); rM := rH;
    for z in Zg do M2 := VerticalJoin(M, Matrix(F, 1, nU, z)); if Rank(M2) gt rM then Append(~reps, z); M := M2; rM +:= 1; end if; end for;
    return Zg, rH, reps;
end function;
// generic point of a branch
function BranchPoint(b)
    N := b[2]; d := b[3];
    K := N le 2 select Rationals() else CyclotomicField(N);
    z := N le 2 select (N eq 1 select 1 else -1) else K.1;
    F := d eq 0 select K else FunctionField(K, d);
    q := [ F!(z^(b[4][j])) * (d eq 0 select F!1 else &*[ F | F.i^(b[5][j][i]) : i in [1..d] ]) : j in [1..6] ];
    return F, q;
end function;
// ---- unit (pair, monomial) terms: term (r, (k,l)) adds x_k x_l (k <= l) to the relation of pair r
function UnitTerms(g)
    out := [];
    for r in [1..6] do for k in [1..4] do for l in [k..4] do
        h := [ (m eq k select 1 else 0) + (m eq l select 1 else 0) - (m eq PAIRS[r][1] select 1 else 0) - (m eq PAIRS[r][2] select 1 else 0) : m in [1..4] ];
        if h eq g then Append(~out, <r, k, l>); end if;
    end for; end for; end for;
    return out;
end function;
function TermVec(F, t) v := [ F!0 : j in [1..nU] ]; v[(t[1]-1)*16 + w2(t[2], t[3])] := 1; return v; end function;
// coboundary annihilator: x in B^3 = im A0 iff x * NT = 0
function CobAnn(F, S3, Syz, SyzS3)
    ns := Nrows(Syz); nr := Nrows(S3); nc := Ncols(S3);
    A0 := ZeroMatrix(F, nU + ns*nr, ns*nc);
    for u in [1..nU] do InsertBlock(~A0, Flat(F, SyzS3[u]), u, 1); end for;
    for s in [1..ns] do InsertBlock(~A0, S3, nU + (s-1)*nr + 1, (s-1)*nc + 1); end for;
    return Transpose(KernelMatrix(Transpose(A0)));
end function;
function Sigma1(F, S3, Syz, v)
    ok, X := IsConsistent(S3, -(Syz * BuildS3(F, toRows(v))));
    error if not ok, "Sigma1: direction not tangent";
    return X;
end function;
