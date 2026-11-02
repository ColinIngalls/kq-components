// NookD1: Nookala dim-2 family (final handoff 11-01), relations x_j x_i = q_ij x_i x_j + extra
B := Rationals();
F0 := B;
F1<u> := FunctionField(F0);
F2<v> := FunctionField(F1);
F3<t> := FunctionField(F2);
F4<s> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x2*x1 - (u)*x1*x2,
  x3*x1 - (1/u)*x1*x3,
  x4*x1 - (u)*x1*x4,
  x3*x2 - (v/u^4)*x2*x3 - (t*x1^2),
  x4*x2 - (u^2/v)*x2*x4,
  x4*x3 - (v)*x3*x4 - (s*x1^2)
];
Eta := [ K!1, K!1, K!1, K!1 ];  // placeholder: eta is recomputed from omega
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;

KnownName := "NookD1"; StId := 90;
StN := 1; StE := [0, 0, 0, 0]; StP := [[5, -3, -3, 1]]; StNC := 14;
StWords := [[3, 4, 4, 4],[2, 4, 4, 4],[1, 3, 3, 4],[1, 3, 4, 3],[1, 4, 3, 3],[1, 2, 3, 4],[1, 2, 4, 3],[1, 3, 2, 4],[1, 3, 4, 2],[1, 4, 2, 3],[1, 4, 3, 2],[1, 2, 2, 4],[1, 2, 4, 2],[1, 4, 2, 2]];
StK<zc> := CyclotomicField(StN);
mS0 := #StP;
if mS0 gt 0 then StF := RationalFunctionField(StK, mS0); else StF := StK; end if;
ss1 := mS0 ge 1 select StF.1 else StF!1; ss2 := mS0 ge 2 select StF.2 else StF!1; ss3 := mS0 ge 3 select StF.3 else StF!1;
StR<[cc]> := PolynomialRing(StF, StNC);
Cands := [*
  <"st090_2211_10", [ cc[1]*cc[9] + 1/ss1*cc[1]*cc[11] + -1*cc[2]*cc[4] + -1/ss1*cc[2]*cc[5], cc[1]*cc[13] + 1/ss1*cc[1]*cc[14] + -1*cc[2]*cc[9] + -1/ss1*cc[2]*cc[11], cc[3] + -1/ss1^2*cc[5], cc[4]*cc[13] + 1/ss1^2*cc[5]*cc[14] + -1*cc[9]^2 + -1/ss1^2*cc[11]^2, cc[4]*cc[14] + cc[5]*cc[13] + -2*cc[9]*cc[11], cc[5]*cc[13]^2 + -1/ss1^2*cc[5]*cc[14]^2 + cc[9]^2*cc[14] + -2*cc[9]*cc[11]*cc[13] + 1/ss1^2*cc[11]^2*cc[14], cc[6] + -1/ss1^2*cc[11], cc[7] + -1*cc[9], cc[8] + -1/ss1^2*cc[11], cc[10] + -1*cc[11], cc[12] + -1/ss1^2*cc[14] ]>,
  <"st090_2211_5", [ cc[1], cc[2], cc[3]*cc[5]*cc[12] + -1*cc[3]*cc[9]^2 + -1*cc[4]^2*cc[12] + cc[4]*cc[6]*cc[9] + cc[4]*cc[8]*cc[9] + -1*cc[5]*cc[6]*cc[8], cc[3]*cc[7] + cc[3]*cc[9] + -1*cc[4]*cc[6] + -1*cc[4]*cc[8], cc[3]*cc[10] + -1*cc[5]*cc[6], cc[3]*cc[11] + -1*cc[5]*cc[8], cc[3]*cc[13] + -1*cc[4]*cc[12], cc[3]*cc[14] + -1*cc[5]*cc[12], cc[4]*cc[7]*cc[12] + cc[4]*cc[9]*cc[12] + -1*cc[5]*cc[6]*cc[12] + -1*cc[5]*cc[8]*cc[12] + -1*cc[6]*cc[7]*cc[9] + cc[6]*cc[8]*cc[10] + -1*cc[7]*cc[8]*cc[9] + cc[8]^2*cc[10], cc[4]*cc[10] + cc[4]*cc[11] + -1*cc[5]*cc[7] + -1*cc[5]*cc[9], cc[4]*cc[11]*cc[12] + -1*cc[5]*cc[8]*cc[13], cc[4]*cc[13] + -1*cc[5]*cc[12] + -1*cc[7]*cc[9] + cc[8]*cc[10], cc[4]*cc[14] + -1*cc[5]*cc[13], cc[5]*cc[6]*cc[10]*cc[12] + -1*cc[5]*cc[7]^2*cc[12] + -2*cc[5]*cc[7]*cc[9]*cc[12] + 2*cc[5]*cc[8]*cc[10]*cc[12] + cc[5]*cc[8]*cc[11]*cc[12] + -1*cc[5]*cc[9]^2*cc[12] + cc[6]*cc[7]*cc[9]*cc[10] + -1*cc[6]*cc[8]*cc[10]^2 + 2*cc[7]*cc[8]*cc[9]*cc[10] + cc[7]*cc[8]*cc[9]*cc[11] + -2*cc[8]^2*cc[10]^2 + -1*cc[8]^2*cc[10]*cc[11], cc[5]*cc[7]*cc[13] + cc[5]*cc[9]*cc[13] + -1*cc[5]*cc[10]*cc[12] + -1*cc[5]*cc[11]*cc[12] + -1*cc[7]*cc[9]*cc[10] + -1*cc[7]*cc[9]*cc[11] + cc[8]*cc[10]^2 + cc[8]*cc[10]*cc[11], cc[5]*cc[8]*cc[13]^2 + -1*cc[5]*cc[11]*cc[12]^2 + -1*cc[8]*cc[9]*cc[10]*cc[13] + -1*cc[8]*cc[9]*cc[11]*cc[13] + cc[8]*cc[10]*cc[11]*cc[12] + cc[9]^2*cc[11]*cc[12], cc[5]*cc[12]*cc[14] + -1*cc[5]*cc[13]^2 + -1*cc[9]^2*cc[14] + cc[9]*cc[10]*cc[13] + cc[9]*cc[11]*cc[13] + -1*cc[10]*cc[11]*cc[12], cc[6]*cc[11] + -1*cc[8]*cc[10], cc[6]*cc[13] + -1*cc[7]*cc[12] + cc[8]*cc[13] + -1*cc[9]*cc[12], cc[6]*cc[14] + -1*cc[10]*cc[12], cc[7]*cc[11]*cc[12] + -1*cc[8]*cc[10]*cc[13] + -1*cc[8]*cc[11]*cc[13] + cc[9]*cc[11]*cc[12], cc[7]*cc[14] + cc[9]*cc[14] + -1*cc[10]*cc[13] + -1*cc[11]*cc[13], cc[8]*cc[14] + -1*cc[11]*cc[12] ]>,
  <"st090_2211_6", [ cc[3] + -1/ss1^2*cc[5], cc[4] + -1/ss1*cc[5], cc[6] + -1/ss1^2*cc[10], cc[7] + -1/ss1*cc[10], cc[8] + -1/ss1^2*cc[11], cc[9] + -1/ss1*cc[11], cc[12] + -1/ss1^2*cc[14], cc[13] + -1/ss1*cc[14] ]>,
  <"st090_2211_7", [ cc[1]^2*cc[14] + -1*cc[1]*cc[2]*cc[10] + -1*cc[1]*cc[2]*cc[11] + cc[2]^2*cc[5], cc[1]*cc[6] + -1/ss1*cc[1]*cc[7] + -1*cc[2]*cc[3] + 1/ss1*cc[2]*cc[4], cc[1]*cc[7]*cc[11] + -ss1*cc[1]*cc[8]*cc[10] + -1*cc[2]*cc[4]*cc[11] + ss1*cc[2]*cc[5]*cc[8], cc[1]*cc[9] + -1/ss1*cc[1]*cc[11] + -1*cc[2]*cc[4] + 1/ss1*cc[2]*cc[5], cc[1]*cc[12] + -1/ss1^2*cc[1]*cc[14] + -1/ss1*cc[2]*cc[7] + -1*cc[2]*cc[8] + 1/ss1*cc[2]*cc[9] + 1/ss1^2*cc[2]*cc[10], cc[1]*cc[13] + -1/ss1*cc[1]*cc[14] + -1*cc[2]*cc[7] + 1/ss1*cc[2]*cc[10], cc[3]*cc[7] + -1/ss1*cc[4]*cc[7] + -1*cc[4]*cc[8] + 1/ss1*cc[4]*cc[9] + -1/ss1^2*cc[4]*cc[11] + -1/ss1*cc[5]*cc[6] + 1/ss1^2*cc[5]*cc[7] + 1/ss1*cc[5]*cc[8], cc[3]*cc[9] + -1*cc[4]*cc[6] + 1/ss1*cc[4]*cc[7] + -1/ss1*cc[4]*cc[9] + 1/ss1^2*cc[4]*cc[11] + 1/ss1*cc[5]*cc[6] + -1/ss1^2*cc[5]*cc[7] + -1/ss1*cc[5]*cc[8], cc[3]*cc[10] + -1*cc[5]*cc[6], cc[3]*cc[11] + -1*cc[5]*cc[8], cc[3]*cc[12] + -4/ss1^3*cc[5]*cc[13] + 3/ss1^4*cc[5]*cc[14] + -1*cc[6]*cc[8] + 1/ss1*cc[6]*cc[9] + 1/ss1*cc[7]*cc[8] + -2/ss1^2*cc[7]*cc[9] + 3/ss1^3*cc[7]*cc[11] + -2/ss1*cc[8]*cc[9] + -2/ss1^2*cc[8]*cc[10] + 2/ss1^2*cc[8]*cc[11] + 2/ss1^2*cc[9]^2 + 3/ss1^3*cc[9]*cc[10] + -2/ss1^3*cc[9]*cc[11] + -3/ss1^4*cc[10]*cc[11], cc[3]*cc[13] + -3/ss1^2*cc[5]*cc[13] + 2/ss1^3*cc[5]*cc[14] + -1/ss1*cc[7]*cc[9] + 2/ss1^2*cc[7]*cc[11] + -1*cc[8]*cc[9] + -1/ss1*cc[8]*cc[10] + 1/ss1*cc[8]*cc[11] + 1/ss1*cc[9]^2 + 2/ss1^2*cc[9]*cc[10] + -1/ss1^2*cc[9]*cc[11] + -2/ss1^3*cc[10]*cc[11], cc[3]*cc[14] + -2/ss1*cc[5]*cc[13] + 1/ss1^2*cc[5]*cc[14] + 1/ss1*cc[7]*cc[11] + -1*cc[8]*cc[10] + 1/ss1*cc[9]*cc[10] + -1/ss1^2*cc[10]*cc[11], cc[4]*cc[7]*cc[11] + ss1*cc[4]*cc[8]*cc[11] + -1*cc[4]*cc[9]*cc[11] + 1/ss1*cc[4]*cc[11]^2 + -ss1*cc[5]*cc[7]*cc[8] + -1/ss1*cc[5]*cc[7]*cc[11] + cc[5]*cc[8]*cc[10] + -1*cc[5]*cc[8]*cc[11], cc[4]*cc[10] + cc[4]*cc[11] + -1*cc[5]*cc[7] + -1*cc[5]*cc[9], cc[4]*cc[12] + -3/ss1^2*cc[5]*cc[13] + 2/ss1^3*cc[5]*cc[14] + -1/ss1*cc[7]*cc[9] + 2/ss1^2*cc[7]*cc[11] + -1*cc[8]*cc[9] + -1/ss1*cc[8]*cc[10] + 1/ss1*cc[8]*cc[11] + 1/ss1*cc[9]^2 + 2/ss1^2*cc[9]*cc[10] + -1/ss1^2*cc[9]*cc[11] + -2/ss1^3*cc[10]*cc[11], cc[4]*cc[13] + -2/ss1*cc[5]*cc[13] + 1/ss1^2*cc[5]*cc[14] + -1*cc[7]*cc[9] + 1/ss1*cc[7]*cc[11] + 1/ss1*cc[9]*cc[10] + -1/ss1^2*cc[10]*cc[11], cc[4]*cc[14] + -1*cc[5]*cc[13], cc[5]*cc[7]*cc[13] + cc[5]*cc[9]*cc[13] + -2/ss1*cc[5]*cc[10]*cc[13] + 1/ss1^2*cc[5]*cc[10]*cc[14] + -2/ss1*cc[5]*cc[11]*cc[13] + 1/ss1^2*cc[5]*cc[11]*cc[14] + -1*cc[7]*cc[9]*cc[10] + -1*cc[7]*cc[9]*cc[11] + 1/ss1*cc[7]*cc[10]*cc[11] + 1/ss1*cc[7]*cc[11]^2 + 1/ss1*cc[9]*cc[10]^2 + 1/ss1*cc[9]*cc[10]*cc[11] + -1/ss1^2*cc[10]^2*cc[11] + -1/ss1^2*cc[10]*cc[11]^2, cc[5]*cc[8]*cc[13] + -3/ss1^2*cc[5]*cc[11]*cc[13] + 2/ss1^3*cc[5]*cc[11]*cc[14] + -1/ss1*cc[7]*cc[9]*cc[11] + 2/ss1^2*cc[7]*cc[11]^2 + -1*cc[8]*cc[9]*cc[11] + -1/ss1*cc[8]*cc[10]*cc[11] + 1/ss1*cc[8]*cc[11]^2 + 1/ss1*cc[9]^2*cc[11] + 2/ss1^2*cc[9]*cc[10]*cc[11] + -1/ss1^2*cc[9]*cc[11]^2 + -2/ss1^3*cc[10]*cc[11]^2, cc[5]*cc[12] + -2/ss1*cc[5]*cc[13] + 1/ss1^2*cc[5]*cc[14] + 1/ss1*cc[7]*cc[11] + -1*cc[8]*cc[10] + 1/ss1*cc[9]*cc[10] + -1/ss1^2*cc[10]*cc[11], cc[5]*cc[13]^2 + -2/ss1*cc[5]*cc[13]*cc[14] + 1/ss1^2*cc[5]*cc[14]^2 + cc[9]^2*cc[14] + -1*cc[9]*cc[10]*cc[13] + 1/ss1*cc[9]*cc[10]*cc[14] + -1*cc[9]*cc[11]*cc[13] + -1/ss1*cc[9]*cc[11]*cc[14] + 1/ss1*cc[10]*cc[11]*cc[13] + -1/ss1^2*cc[10]*cc[11]*cc[14] + 1/ss1*cc[11]^2*cc[13], cc[6]*cc[7] + -1/ss1*cc[6]*cc[10] + -1/ss1*cc[7]^2 + 1/ss1^2*cc[7]*cc[10] + -1*cc[8]*cc[9] + 1/ss1*cc[8]*cc[11] + 1/ss1*cc[9]^2 + -1/ss1^2*cc[9]*cc[11], cc[6]*cc[11] + -1*cc[8]*cc[10], cc[6]*cc[13] + -1/ss1*cc[7]*cc[13] + -1*cc[9]*cc[12] + 1/ss1*cc[9]*cc[13] + -1/ss1^2*cc[9]*cc[14] + -1/ss1*cc[10]*cc[12] + 1/ss1^2*cc[10]*cc[13] + 1/ss1*cc[11]*cc[12], cc[6]*cc[14] + -1*cc[10]*cc[12], cc[7]^2*cc[11] + -ss1*cc[7]*cc[8]*cc[10] + -1/ss1*cc[7]*cc[10]*cc[11] + ss1*cc[8]*cc[9]*cc[11] + cc[8]*cc[10]^2 + -1*cc[8]*cc[11]^2 + -1*cc[9]^2*cc[11] + 1/ss1*cc[9]*cc[11]^2, cc[7]*cc[11]*cc[13] + -ss1*cc[8]*cc[10]*cc[13] + ss1*cc[9]*cc[11]*cc[12] + -1*cc[9]*cc[11]*cc[13] + 1/ss1*cc[9]*cc[11]*cc[14] + cc[10]*cc[11]*cc[12] + -1/ss1*cc[10]*cc[11]*cc[13] + -1*cc[11]^2*cc[12], cc[7]*cc[12] + -1/ss1*cc[7]*cc[13] + -1*cc[8]*cc[13] + 1/ss1*cc[9]*cc[13] + -1/ss1^2*cc[9]*cc[14] + -1/ss1*cc[10]*cc[12] + 1/ss1^2*cc[10]*cc[13] + 1/ss1*cc[11]*cc[12], cc[7]*cc[14] + cc[9]*cc[14] + -1*cc[10]*cc[13] + -1*cc[11]*cc[13], cc[8]*cc[10]*cc[12]*cc[13] + -1/ss1*cc[8]*cc[10]*cc[13]^2 + -1/ss1*cc[8]*cc[11]*cc[13]^2 + -1*cc[9]*cc[11]*cc[12]^2 + 2/ss1*cc[9]*cc[11]*cc[12]*cc[13] + -2/ss1^3*cc[9]*cc[11]*cc[13]*cc[14] + 1/ss1^4*cc[9]*cc[11]*cc[14]^2 + -1/ss1*cc[10]*cc[11]*cc[12]^2 + 1/ss1^3*cc[10]*cc[11]*cc[12]*cc[14] + 1/ss1^3*cc[10]*cc[11]*cc[13]^2 + -1/ss1^4*cc[10]*cc[11]*cc[13]*cc[14] + 1/ss1*cc[11]^2*cc[12]^2 + -1/ss1^3*cc[11]^2*cc[12]*cc[14] + 1/ss1^3*cc[11]^2*cc[13]^2, cc[8]*cc[14] + -1*cc[11]*cc[12], cc[9]*cc[12]*cc[14] + -2/ss1*cc[9]*cc[13]*cc[14] + 1/ss1^2*cc[9]*cc[14]^2 + -1*cc[10]*cc[12]*cc[13] + 1/ss1*cc[10]*cc[12]*cc[14] + 1/ss1*cc[10]*cc[13]^2 + -1/ss1^2*cc[10]*cc[13]*cc[14] + -1/ss1*cc[11]*cc[12]*cc[14] + 1/ss1*cc[11]*cc[13]^2 ]>,
  <"st090_2211_8", [ cc[1], cc[2], cc[3]*cc[5]*cc[12] + -1*cc[3]*cc[9]^2 + -1*cc[4]^2*cc[12] + 2*cc[4]*cc[8]*cc[9] + -1*cc[5]*cc[8]^2, cc[3]*cc[11] + -1*cc[5]*cc[8], cc[3]*cc[13] + cc[4]*cc[12] + -2*cc[8]*cc[9], cc[3]*cc[14] + -1*cc[5]*cc[12], cc[4]*cc[11]*cc[12] + cc[5]*cc[8]*cc[13] + -2*cc[8]*cc[9]*cc[11], cc[4]*cc[13] + cc[5]*cc[12] + -1*cc[8]*cc[11] + -1*cc[9]^2, cc[4]*cc[14] + cc[5]*cc[13] + -2*cc[9]*cc[11], cc[5]*cc[8]*cc[13]^2 + -1*cc[5]*cc[11]*cc[12]^2 + -2*cc[8]*cc[9]*cc[11]*cc[13] + cc[8]*cc[11]^2*cc[12] + cc[9]^2*cc[11]*cc[12], cc[5]*cc[12]*cc[14] + -1*cc[5]*cc[13]^2 + -1*cc[9]^2*cc[14] + 2*cc[9]*cc[11]*cc[13] + -1*cc[11]^2*cc[12], cc[6] + -1*cc[8], cc[7] + -1*cc[9], cc[8]*cc[14] + -1*cc[11]*cc[12], cc[10] + -1*cc[11] ]> *];
// ---- exact membership of a known (twisted, diagonalised) algebra in candidate components
// (isomorphism_and_families.md 2.2).  Loaded after twist/out/<name>.m (K, Rels, Eta) and a
// generated block with the stratum data (StN, StE, StP, StWords, StNC, rings StK<zc>, StF,
// StR<[cc]>, Cands = [* <name, Gens> *]).
// omega = the 1-dim R(x)V(x)V cap V(x)R(x)V cap V(x)V(x)R; eta recomputed from omega by the
// rotation rule omega[rot w] = omega[w] eta[w_D]; then for every pi in S4 and every primitive
// StN-th root rho in the known field (adjoined if missing) the stage-I containment test.
// A hit: the known algebra (generic in its parameters) lies on that component.
tM := Realtime();
KK := K; Dn := 4;
Rm := ZeroMatrix(KK, #Rels, Dn^2);
for i in [1..#Rels] do
    cs := Coefficients(Rels[i]); ms := Monomials(Rels[i]);
    for j in [1..#cs] do
        w := ElementToSequence(ms[j]);
        error if #w ne 2, "non-quadratic relation";
        Rm[i, (w[1]-1)*Dn + w[2]] +:= cs[j];
    end for;
end for;
Rp := KernelMatrix(Transpose(Rm));
idx := func< a, b, c, d | (((a-1)*Dn + (b-1))*Dn + (c-1))*Dn + d >;
Em := ZeroMatrix(KK, Dn^4, 3 * Nrows(Rp) * Dn^2);
col := 0;
for pos in [1..3] do
    for r in [1..Nrows(Rp)] do
        for u, v in [1..Dn] do
            col +:= 1;
            for a, b in [1..Dn] do
                ph := Rp[r, (a-1)*Dn + b];
                if ph eq 0 then continue; end if;
                if pos eq 1 then Em[idx(a, b, u, v), col] +:= ph;
                elif pos eq 2 then Em[idx(u, a, b, v), col] +:= ph;
                else Em[idx(u, v, a, b), col] +:= ph; end if;
            end for;
        end for;
    end for;
end for;
Wm := KernelMatrix(Em);
printf "KNOWN %o rank_R=%o dim_omega=%o (%.1os)\n", KnownName, Rank(Rm), Nrows(Wm), Realtime(tM);
error if Nrows(Wm) ne 1, "superpotential space not 1-dimensional";
rotw := func< w | [w[Dn]] cat w[1..Dn-1] >;
function Build(F)
    om := AssociativeArray();
    for a, b, c, d in [1..Dn] do
        x := F!Wm[1, idx(a, b, c, d)];
        if x ne 0 then om[[a, b, c, d]] := x; end if;
    end for;
    et := [ F!0 : i in [1..Dn] ];
    for w in Keys(om) do
        error if not IsDefined(om, rotw(w)), "omega not twisted cyclic";
        rr := om[rotw(w)] / om[w];
        if et[w[Dn]] eq 0 then et[w[Dn]] := rr; else error if et[w[Dn]] ne rr, "eta inconsistent"; end if;
    end for;
    return om, et;
end function;
PhiN := CyclotomicPolynomial(StN);
rhos := Roots(ChangeRing(PhiN, KK));
if #rhos eq 0 then
    KK := ext< KK | Factorization(ChangeRing(PhiN, KK))[1][1] >;
    rhos := Roots(ChangeRing(PhiN, KK));
    printf "KNOWN %o adjoined a primitive %o-th root of unity\n", KnownName, StN;
end if;
rhos := [ t[1] : t in rhos ];
om0, eta0 := Build(KK);
printf "KNOWN %o eta %o (file: %o)\n", KnownName, eta0, Eta;
AllRotS := {};
for k in [1..StNC] do w := StWords[k]; for st in [1..Dn] do Include(~AllRotS, w); w := rotw(w); end for; end for;
mS := #StP;
if mS gt 0 then
    QinvS := Transpose(Solution(Transpose(Matrix(Integers(), mS, Dn, StP)), IdentityMatrix(Integers(), mS)));
else
    QinvS := IdentityMatrix(Integers(), Dn);
end if;
hits := []; why := {* *};
for rho in rhos do
    if Degree(StK) eq 1 then hS := func< x | KK!x >; else hS := hom< StK -> KK | rho >; end if;
    evS := function(x, sp)
        if mS eq 0 then return hS(x); end if;
        ev := func< f | &+[ KK | hS(cs[i]) * &*[ KK | sp[j]^Degree(ms[i], j) : j in [1..mS] ] : i in [1..#cs] ]
                        where cs, ms := CoefficientsAndMonomials(f) >;
        return ev(Numerator(x)) / ev(Denominator(x));
    end function;
    for pi in Sym(Dn) do
        etap := [ KK!0 : i in [1..Dn] ];
        for i in [1..Dn] do etap[i^pi] := eta0[i]; end for;
        omp := AssociativeArray();
        for w in Keys(om0) do omp[[ w[p]^pi : p in [1..Dn] ]] := om0[w]; end for;
        if exists{ w : w in Keys(omp) | w notin AllRotS } then Include(~why, "support"); continue; end if;
        sp := [];
        if mS gt 0 then
            y := [ etap[i] / rho^StE[i] : i in [1..Dn] ];
            sp := [ &*[ KK | y[i]^QinvS[i, j] : i in [1..Dn] ] : j in [1..mS] ];
        end if;
        if exists{ i : i in [1..Dn] | rho^StE[i] * &*[ KK | sp[j]^StP[j][i] : j in [1..mS] ] ne etap[i] } then Include(~why, "eta"); continue; end if;
        cp := [ IsDefined(omp, StWords[j]) select omp[StWords[j]] else KK!0 : j in [1..StNC] ];
        for ci in [1..#Cands] do
            ok := true;
            for g in Cands[ci][2] do
                cs, ms := CoefficientsAndMonomials(g);
                if &+[ KK | evS(cs[i], sp) * &*[ KK | cp[j]^Degree(ms[i], cc[j]) : j in [1..StNC] ] : i in [1..#cs] ] ne 0 then
                    ok := false; break;
                end if;
            end for;
            if not ok then Include(~why, "ideal:" cat Cands[ci][1]); end if;
            if ok then
                Append(~hits, Cands[ci][1]);
                printf "KMATCH %o %o pi=%o rho=%o\n", KnownName, Cands[ci][1], [ i^pi : i in [1..Dn] ], rho;
            end if;
        end for;
    end for;
end for;
printf "KRESULT %o stratum %o twisted=%o members_of %o (%.1os)\n", KnownName, StId, Twisted, Setseq(Set(hits)), Realtime(tM);
printf "KWHY %o %o\n", KnownName, why;
printf "KSUPPORT %o %o\n", KnownName, Sort([ w : w in Keys(om0) ]);
quit;
