// Task 1 (exact): order-2 obstruction of every pair of live weights at the generic point of every branch in [LO..HI].
// Classes: the unit (pair, monomial) terms of each live nonzero weight (checked tangent and independent mod
// Hom(R,R) + B, spanning HH2_gamma).  For live gamma <= delta: PB line with the dimension of the span of
// beta(v_i, w_j) mod B^3 (v_i, w_j unit terms of gamma, delta; i <= j if gamma = delta).  0 <=> every pair of
// classes (and, for gamma = delta, every class of HH2_gamma: q(v) = beta(v,v)/2) is unobstructed at order 2.
SetColumns(0);
load "kq_lib.m"; load "branches_data.m";
if not assigned LO then LO := 1; end if; if not assigned HI then HI := #BR; end if;
if Type(LO) eq MonStgElt then LO := StringToInteger(LO); end if; if Type(HI) eq MonStgElt then HI := StringToInteger(HI); end if;
gi := func< g | Index(GAMMAS, g) >;
for bi in [LO..Min(HI, #BR)] do
    b := BR[bi]; t0 := Realtime();
    F, q := BranchPoint(b);
    rr := KQRows(F, q);
    S3, L3, Syz, SyzS3, Mc, H0 := Setup(F, rr);
    NT := CobAnn(F, S3, Syz, SyzS3);
    live := [ g : g in b[6] | g ne [0,0,0,0] ];
    reps := AssociativeArray(); okall := true;
    for g in live do
        ts := UnitTerms(g); vs := [ TermVec(F, t) : t in ts ];
        tang := forall{ v : v in vs | IsZero(Vector(F, v) * Mc) };
        H0g := [ v : v in H0 | not IsZero(Vector(F, v)) and forall{ u : u in [1..nU] | v[u] eq 0 or WT[u] eq g } ];
        r0 := #H0g eq 0 select 0 else Rank(Matrix(F, #H0g, nU, &cat H0g));
        indep := Rank(Matrix(F, #H0g + #vs, nU, &cat (H0g cat vs))) eq r0 + #vs;
        if not (tang and indep) then okall := false; printf "UNITBAD %o %o tangent=%o indep=%o\n", bi, g, tang, indep; end if;
        reps[g] := vs;
    end for;
    X := AssociativeArray(); SS := AssociativeArray();
    for g in live do X[g] := [ Sigma1(F, S3, Syz, v) : v in reps[g] ]; SS[g] := [ BuildS3(F, toRows(v)) : v in reps[g] ]; end for;
    nob := 0; npairs := 0;
    for a in [1..#live] do for c in [a..#live] do
        g := live[a]; d := live[c];
        ims := [];
        for i in [1..#reps[g]] do for j in [1..#reps[d]] do
            if g eq d and j lt i then continue; end if;
            Append(~ims, Eltseq(Flat(F, X[g][i] * SS[d][j] + X[d][j] * SS[g][i]) * NT));
        end for; end for;
        rk := Rank(Matrix(F, #ims, Nrows(Transpose(NT)) eq 0 select 0 else Ncols(NT), &cat ims));
        npairs +:= 1; if rk gt 0 then nob +:= 1; end if;
        printf "PB %o %o %o %o\n", bi, gi(g), gi(d), rk;
    end for; end for;
    // joint span per target weight w = g + d (all pairs of live weights)
    byw := AssociativeArray();
    for a in [1..#live] do for c in [a..#live] do
        g := live[a]; d := live[c]; w := [ g[k] + d[k] : k in [1..4] ];
        if not IsDefined(byw, w) then byw[w] := []; end if;
        for i in [1..#reps[g]] do for j in [1..#reps[d]] do
            if g eq d and j lt i then continue; end if;
            Append(~byw[w], Eltseq(Flat(F, X[g][i] * SS[d][j] + X[d][j] * SS[g][i]) * NT));
        end for; end for;
    end for; end for;
    for w in Keys(byw) do
        rw := Rank(Matrix(F, #byw[w], Ncols(NT), &cat byw[w]));
        if rw gt 0 then printf "PW %o %o %o\n", bi, w, rw; end if;
    end for;
    printf "BRDONE %o N=%o dim=%o live=%o units_ok=%o pairs=%o obstructed=%o cok=%o (%.1os)\n", bi, b[2], b[3], #live, okall, npairs, nob, Ncols(NT), Realtime(t0);
end for;
quit;
