// Item D2 (handoff 2026-10-31): per codim-4 class and every subset S' of its nonzero live weights:
//  - component of Tbar_{S'} through the branch = coset Q0 * (subtorus perpendicular to the live characters of S'),
//    Q0 = a random rational point of the branch (checked: live set at Q0 = S);
//  - generic live set of that coset; dim HH2_gamma (gamma in S') at its generic point;
//  - exact naive flatness: K_Q + sum_{gamma in S'} sum_i t_{gamma,i} (unit term i of gamma), rank S3 = 44 over K(v, t).
SetColumns(0);
load "../strata/kq_lib.m"; load "../strata/branches_data.m"; load "d2_data.m";
if not assigned LO then LO := 1; end if; if not assigned HI then HI := #CL; end if;
if Type(LO) eq MonStgElt then LO := StringToInteger(LO); end if; if Type(HI) eq MonStgElt then HI := StringToInteger(HI); end if;
SetSeed(20261031);
pidx := func< i, j | Index(PAIRS, [i, j]) >;
// gamma live iff for every l with gamma_l >= 0: prod_{k ne l} q_kl^gamma_k = 1   (x_l x_k = q_kl x_k x_l)
function Chars(g)
    out := [];
    for l in [1..4] do if g[l] lt 0 then continue; end if;
        v := [ 0 : r in [1..6] ];
        for k in [1..4] do if k eq l or g[k] eq 0 then continue; end if;
            if k lt l then v[pidx(k, l)] +:= g[k]; else v[pidx(l, k)] -:= g[k]; end if;
        end for;
        if v ne [0,0,0,0,0,0] then Append(~out, v); end if;
    end for;
    return out;
end function;
evch := func< q, v | &*[ q[r]^v[r] : r in [1..6] ] >;
liveAt := func< q | [ g : g in GAMMAS | g ne [0,0,0,0] and forall{ v : v in Chars(g) | evch(q, v) eq 1 } ] >;
for ci in [LO..Min(HI, #CL)] do
    cl := CL[ci]; br := cl[1]; N := cl[2]; d := cl[3]; rho := cl[4]; E := cl[5]; S := cl[6];
    K := N le 2 select Rationals() else CyclotomicField(N);
    z := N le 2 select (N eq 1 select K!1 else K!-1) else K.1;
    repeat
        u0 := [ K!(Random([2..60]) * Random([-1,1])) / Random([1..60]) : i in [1..d] ];
        Q0 := [ z^rho[r] * &*[ K | u0[i]^E[r][i] : i in [1..d] ] : r in [1..6] ];
    until Set(liveAt(Q0)) eq Set(S);
    printf "\n=== CLASS b%o  N=%o  S=%o  Q0=%o\n", br, N, S, Q0;
    for sub in Subsets(Set(S)) do
        Sp := Sort(SetToSequence(sub)); t0 := Realtime();
        L := &cat[ Chars(g) : g in Sp ];
        if #L eq 0 then Km := IdentityMatrix(Integers(), 6);
        else Km := KernelMatrix(Transpose(Matrix(Integers(), #L, 6, &cat L))); end if;
        m := Nrows(Km);
        // generic point of the coset
        Fv := m eq 0 select K else FunctionField(K, m);
        qv := [ Fv!Q0[r] * (m eq 0 select Fv!1 else &*[ Fv | Fv.i^Km[i][r] : i in [1..m] ]) : r in [1..6] ];
        glive := liveAt(qv);
        rr := KQRows(Fv, qv);
        S3, L3, Syz, SyzS3, Mc, H0 := Setup(Fv, rr);
        hh := [ #reps where _, _, reps := WeightPart(Fv, Mc, H0, g) : g in Sp ];
        // naive flatness
        terms := &cat[ UnitTerms(g) : g in Sp ];
        if #terms eq 0 then flat := true; else
            Ft := FunctionField(K, m + #terms);
            qt := [ Ft!Q0[r] * (m eq 0 select Ft!1 else &*[ Ft | Ft.i^Km[i][r] : i in [1..m] ]) : r in [1..6] ];
            rows := KQRows(Ft, qt);
            for k in [1..#terms] do tt := terms[k]; rows[tt[1]][w2(tt[2], tt[3])] +:= Ft.(m + k); end for;
            rk := Rank(BuildS3(Ft, rows)); flat := rk eq 44;
        end if;
        printf "SUB b%o S'=%o cosetdim=%o genlive=%o hh2=%o nterms=%o naive_flat=%o fibre_pred=%o (%.1os)\n",
            br, Sp, m, glive, hh, #terms, flat, m + (#hh eq 0 select 0 else &+hh), Realtime(t0);
    end for;
end for;
quit;
