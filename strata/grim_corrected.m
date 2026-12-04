// CORRECTED Grimley Theorem 3.9 (see grimfix/README.md); was: Grimley, arXiv 1606.01727, Theorem 3.9 AS PRINTED (G = 1, chi = 1), Lambda_q: x_i x_j = -q_ij x_j x_i.
// Circle product (x^gam)(eps_kap)^* o (x^alp)(eps_bet)^*; bracket on HH^2: [f,g] = f o g - (-1)^{(m-1)(l-1)} g o f = f o g + g o f.
// HH^2_w basis: (x^alp) eps*_bet, |alp| = |bet| = 2, bet - alp = w.  For every branch and pair of live weights: rank of
// the span of the brackets of basis elements (projected: 0 unless w1 + w2 is in C_Q), compared with the exact rank (PB).
SetColumns(0);
load "kq_lib.m"; load "branches_data.m";
if not assigned LO then LO := 1; end if; if not assigned HI then HI := #BR; end if;
if Type(LO) eq MonStgElt then LO := StringToInteger(LO); end if; if Type(HI) eq MonStgElt then HI := StringToInteger(HI); end if;
n := 4;
function Circ(F, Q, gam, kap, alp, bet)
    qq := func< i, j | i eq j select F!(-1) else (i lt j select Q[Index(PAIRS, [i, j])] else 1 / Q[Index(PAIRS, [j, i])]) >;
    mq := func< i, j | -qq(i, j) >;
    out := AssociativeArray();
    for r in [1..n] do
        if alp[r] ne 1 then continue; end if;
        tot := [ kap[l] + bet[l] - (l eq r select 1 else 0) : l in [1..n] ];
        if exists{ l : l in [1..n] | tot[l] lt 0 } then continue; end if;
        // rho'_l = tot_l (l < r, rho''_l = 0), rho'_l = bet_l (l > r), bet_r <= rho'_r <= tot_r
        if exists{ l : l in [1..n] | (l lt r and tot[l] lt bet[l]) or (l gt r and tot[l] lt bet[l]) } then continue; end if;
        for x in [bet[r]..tot[r]] do
            rp := [ l lt r select tot[l] else (l gt r select bet[l] else x) : l in [1..n] ];
            rpp := [ tot[l] - rp[l] : l in [1..n] ];
            d := [ rp[l] - bet[l] : l in [1..n] ];
            sgn := (-1)^((&+d) * (&+bet + 1));
            // CORRECTED Q (grimfix/README.md): boundary terms l = r, k = r of the diagonal restored; Lemma 3.7 corrected
            // (beta_l and gamma_l exchanged in its first two products; mixed product only over t < r < u).
            Qf := F!1;
            for s in [1..r-1] do Qf *:= mq(s, r)^(alp[s] * (rpp[r] + 1)); end for;
            for k, l in [1..n] do if k lt l and l le r then Qf *:= qq(k, l)^(bet[k] * d[l]); end if; end for;
            for k, l in [1..n] do if r le k and k lt l then Qf *:= qq(k, l)^(rpp[k] * bet[l]); end if; end for;
            for s in [r+1..n] do Qf *:= mq(r, s)^(alp[s] * (d[r] + 1)); end for;
            for t in [1..r-1] do for u in [r+1..n] do Qf *:= mq(t, u)^(alp[t] * alp[u] + alp[u] * d[t] + alp[t] * rpp[u]); end for; end for;
            for s in [1..r-1] do for v in [s+1..n] do Qf *:= mq(s, v)^(-alp[s] * gam[v]); end for; end for;
            for v in [1..r-1] do for s in [r+1..n] do Qf *:= mq(v, s)^(-(gam[v] + alp[v]) * alp[s]); end for; end for;
            for s in [r+1..n] do for v in [r..s-1] do Qf *:= mq(v, s)^(-gam[v] * alp[s]); end for; end for;
            na := [ alp[l] + gam[l] - (l eq r select 1 else 0) : l in [1..n] ];
            if exists{ l : l in [1..n] | na[l] gt 1 or na[l] lt 0 } then continue; end if;      // x_l^2 = 0 in Lambda_q
            key := <na, tot>;
            if IsDefined(out, key) then out[key] +:= sgn * Qf; else out[key] := sgn * Qf; end if;
        end for;
    end for;
    return out;
end function;
function Br(F, Q, a1, b1, a2, b2)       // [ x^a1 eps*_b1 , x^a2 eps*_b2 ] = f o g + g o f
    o1 := Circ(F, Q, a1, b1, a2, b2); o2 := Circ(F, Q, a2, b2, a1, b1);
    for k in Keys(o2) do if IsDefined(o1, k) then o1[k] +:= o2[k]; else o1[k] := o2[k]; end if; end for;
    return o1;
end function;
// degree-3 basis keys of weight w: (alpha', beta'), |alpha'| = |beta'| = 3
function Basis3(w)
    out := [];
    for a in CartesianPower([0,1], 4) do
        al := [ a[i] : i in [1..4] ]; if &+al ne 3 then continue; end if;
        be := [ al[i] + w[i] : i in [1..4] ];
        if exists{ i : i in [1..4] | be[i] lt 0 } then continue; end if;
        Append(~out, <al, be>);
    end for;
    return out;
end function;
function Basis2(w)
    out := [];
    for a in CartesianPower([0,1], 4) do
        al := [ a[i] : i in [1..4] ]; if &+al ne 2 then continue; end if;
        be := [ al[i] + w[i] : i in [1..4] ];
        if exists{ i : i in [1..4] | be[i] lt 0 } then continue; end if;
        Append(~out, <al, be>);
    end for;
    return out;
end function;
// exact PB ranks
EXACT := AssociativeArray();
for f in [ "logs/t1_" cat IntegerToString(k) cat ".log" : k in [0..7] ] do
    for l in Split(Read(f), "\n") do
        if #l gt 3 and l[1..3] eq "PB " then s := [ StringToInteger(x) : x in Split(l[4..#l], " ") ]; EXACT[<s[1], s[2], s[3]>] := s[4]; end if;
    end for;
end for;
gi := func< g | Index(GAMMAS, g) >;
EXW := AssociativeArray();
for f in [ "logs/t1w_" cat IntegerToString(k) cat ".log" : k in [0..7] ] do
    for l in Split(Read(f), "\n") do
        if #l gt 3 and l[1..3] eq "PW " then
            i1 := Index(l, "["); i2 := Index(l, "]");
            bi := StringToInteger(Split(l[4..i1-1], " ")[1]);
            w := [ StringToInteger(x) : x in Split(l[i1+1..i2-1], ", ") ];
            EXW[<bi, w>] := StringToInteger(Split(l[i2+1..#l], " ")[1]);
        end if;
    end for;
end for;
wagree := 0; wdis := 0;
nagree := 0; ndis := 0; disl := [];
for bi in [LO..Min(HI, #BR)] do
    b := BR[bi]; F, Q := BranchPoint(b);
    live := [ g : g in b[6] | g ne [0,0,0,0] ];
    BYW := AssociativeArray(); WS := {};
    liveset := Set(b[6]);
    for a in [1..#live] do for c in [a..#live] do
        g := live[a]; d := live[c]; w := [ g[k] + d[k] : k in [1..4] ];
        B2g := Basis2(g); B2d := Basis2(d); B3 := Basis3(w);
        // projection: w must be live at Q -- test the C_Q condition directly (A-side characters, any w)
        livew := forall{ l : l in [1..4] | w[l] lt 0 or &*[ F | (k lt l select Q[Index(PAIRS, [k, l])] else 1 / Q[Index(PAIRS, [l, k])])^w[k] : k in [1..4] | k ne l ] eq 1 }
                 and forall{ l : l in [1..4] | w[l] ge -1 };
        vecs := [];
        for i in [1..#B2g] do for j in [1..#B2d] do
            if g eq d and j lt i then continue; end if;
            o := Br(F, Q, B2g[i][1], B2g[i][2], B2d[j][1], B2d[j][2]);
            for k in Keys(o) do error if not (k in B3), "output outside the degree-3 weight-w basis"; end for;
            Append(~vecs, [ IsDefined(o, k) select o[k] else F!0 : k in B3 ]);
        end for; end for;
        rg := (livew and #B3 gt 0) select Rank(Matrix(F, #vecs, #B3, &cat vecs)) else 0;
        Include(~WS, w);
        if livew and #B3 gt 0 then if IsDefined(BYW, w) then BYW[w] cat:= vecs; else BYW[w] := vecs; end if; end if;
        x := Min(gi(g), gi(d)); y := Max(gi(g), gi(d));
        re := EXACT[<bi, x, y>];
        if rg eq re then nagree +:= 1; else ndis +:= 1; if #disl lt 40 then Append(~disl, <bi, b[3], b[2], g, d, w, rg, re>); end if; end if;
        printf "GC %o %o %o %o %o\n", bi, x, y, rg, re;
    end for; end for;
    for w in WS do
        rf := IsDefined(BYW, w) select Rank(Matrix(F, #BYW[w], #BYW[w][1], &cat BYW[w])) else 0;
        re := IsDefined(EXW, <bi, w>) select EXW[<bi, w>] else 0;
        if rf eq re then wagree +:= 1; else wdis +:= 1; printf "GWDIS branch %o w %o formula %o exact %o\n", bi, w, rf, re; end if;
    end for;
end for;
printf "JOINTSPANS %o..%o agree=%o disagree=%o\n", LO, HI, wagree, wdis;
printf "GRIMCORRDONE %o..%o agree=%o disagree=%o\n", LO, HI, nagree, ndis;
for x in disl do printf "GDIS branch %o dim %o N %o g %o d %o w %o grimley %o exact %o\n", x[1], x[2], x[3], x[4], x[5], x[6], x[7], x[8]; end for;
quit;
