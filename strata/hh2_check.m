SetColumns(0);
// exact HH2_gamma at the generic point of every branch in [LO..HI]; compare support with the C_Q live set.
load "kq_lib.m"; load "branches_data.m";
if not assigned LO then LO := 1; end if; if not assigned HI then HI := #BR; end if;
if Type(LO) eq MonStgElt then LO := StringToInteger(LO); end if; if Type(HI) eq MonStgElt then HI := StringToInteger(HI); end if;
for bi in [LO..Min(HI, #BR)] do
    b := BR[bi]; t0 := Realtime();
    F, q := BranchPoint(b);
    rr := KQRows(F, q);
    S3, L3, Syz, SyzS3, Mc, H0 := Setup(F, rr);
    dims := [];
    for g in GAMMAS do Zg, rH, reps := WeightPart(F, Mc, H0, g); Append(~dims, #reps); end for;
    supp := [ GAMMAS[i] : i in [1..#GAMMAS] | dims[i] gt 0 ];
    pred := b[6];
    formula := &+[ NCOMBO[i] : i in [1..#GAMMAS] | GAMMAS[i] in pred ];
    printf "HH2B %o N=%o dim=%o A3=%o HH2_0=%o formula=%o support_eq_live=%o dims=%o (%.1os)\n", bi, b[2], b[3], Nrows(L3),
        &+dims, formula, Set(supp) eq Set(pred), [ <GAMMAS[i], dims[i], NCOMBO[i]> : i in [1..#GAMMAS] | dims[i] gt 0 or GAMMAS[i] in pred ], Realtime(t0);
end for;
quit;
