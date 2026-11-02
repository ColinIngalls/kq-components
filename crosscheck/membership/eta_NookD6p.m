// NookD6p: Nookala dim-2 family (final handoff 11-01), relations x_j x_i = q_ij x_i x_j + extra
B := Rationals();
F0 := B;
F1<u> := FunctionField(F0);
F2<v> := FunctionField(F1);
F3<t> := FunctionField(F2);
F4<s> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x2*x1 - (v)*x1*x2 - (t*x4^2),
  x3*x1 - (u)*x1*x3,
  x4*x1 - (1/u)*x1*x4,
  x3*x2 - (1/(u*v^2))*x2*x3 - ((u^2*v+1)/(u*v^2*(u^2*v-1))*t*s*x1*x4),
  x4*x2 - (u)*x2*x4,
  x4*x3 - (v)*x3*x4 - (s*x1^2)
];
Eta := [ K!1, K!1, K!1, K!1 ];  // placeholder: eta is recomputed from omega
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;
KnownName := "NookD6p";
// ---- omega-derived eta and satisfied atoms of a known algebra (stratum assignment);
// shared first part with membership_tail.m.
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
om0, eta0 := Build(KK);
printf "KETA %o %o (file: %o)\n", KnownName, eta0, Eta;
// atoms: contents of primitive roots of length-4 words; satisfied iff eta^content = 1
prim := function(w) for p in [1..4] do if 4 mod p eq 0 and &cat[ w[1..p] : i in [1..4 div p] ] eq w then return w[1..p]; end if; end for; end function;
ats := { [ #[x : x in prim([a,b,c,d]) | x eq i] : i in [1..4] ] : a, b, c, d in [1..4] };
sat := [ at : at in Sort(Setseq(ats)) | &*[ KK | eta0[i]^at[i] : i in [1..4] ] eq 1 ];
printf "KATOMS %o %o\n", KnownName, sat;
printf "KSUPP %o %o\n", KnownName, Sort(Setseq({ [ #[x : x in w | x eq i] : i in [1..4] ] : w in Keys(om0) }));
quit;
