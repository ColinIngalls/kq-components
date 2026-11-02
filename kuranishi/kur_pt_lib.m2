-- kur_pt_lib.m2 (2026-11-02): kur_gen_lib.m2 with some c's fixed (FIX := given values) and extra c's set to 0 (ZERO, 1-based) to kill the u-redundancy
-- (c_6, c_8 shift u_1, u_2), so that the fixed fibre is 0-dimensional; then its points (explicit corrections).
-- runPt(p, seed, uvals, fixvals): p = 0 -> over QQ; uvals / fixvals = explicit integers (same in every char, so
-- mod-p results can be compared / reconstructed).  No minimalPrimes on a positive-dimensional ideal.
-- Optional globals read by runPt: FIELD (a ring: work over it instead of QQ / ZZ/p, e.g. frac(QQ[a1,a2]) for the
-- generic point of the branch), EXTRA (a function (R, cT) -> ideal added to the equations, e.g. a saturation variable
-- named w), ZERO, FIX (lists of 1-based c indices).  After a run IDEAL, CTV, YV hold the ideal and its c / y variables.
pr = x -> (print x; stdio << flush);
cInfo = s -> (w := separate(" ", s); (value substring(1, w#1) - 1, value substring(1, 1, w#2), value substring(3, 1, w#2)));
runPt = (p, seed, uvals, fixvals) -> (
    t0 := cpuTime(); setRandomSeed seed;
    Fp := if instance(FIELD, Ring) then FIELD else if p == 0 then QQ else ZZ/p;
    zp := {};
    if CYCN > 2 then (
        if p % CYCN != 1 then error "need p = 1 mod N";
        cp := cyc0_0; g := 2;
        while (z0 := (g_Fp)^((p-1)//CYCN); (map(Fp, A0, {z0} | toList(#gens A0 - 1 : 1_Fp))) cp != 0) do g = g + 1;
        zp = {(g_Fp)^((p-1)//CYCN)});
    uv := apply(uvals, a -> promote(a, Fp));
    nA := #gens A0;
    Tp := Fp[apply(drop(gens T, nA), v -> baseName v)];
    sp := map(Tp, T, apply(zp | uv, a -> a_Tp) | gens Tp);
    at0 := map(Fp, Tp, toList(#gens Tp : 0_Fp));
    pr("p " | toString p | " seed " | toString seed | " point " | toString(zp | uv));
    S3 := sp buildS3(T, RELS);
    S30 := at0 S3;
    kd := 48 - rank S30;
    pr("syzygy dim at the point: " | toString kd);
    if kd != 4 then (pr "KURVERDICT BAD_SYZYGY_DIM"; exit 0);
    sig := matrix apply(4, s -> (Ks := ker transpose S30^(ROWS#s);
        if numgens Ks != 1 then (pr "KURVERDICT BAD_HOMOG_SYZ"; exit 0);
        v := flatten entries gens Ks; apply(48, R -> (q := position(ROWS#s, x -> x == R); if q === null then 0_Fp else v#q))));
    piv := apply(4, s -> (ROWS#s)#(position(ROWS#s, R -> sig_(s, R) != 0)));
    pr("pivots " | toString piv);
    -- gauge tangents at c = 0
    R0 := apply(6, r -> apply(16, k -> at0 sp (RELS#r#k)));
    pc := apply(PAIRS, ij -> 4*(ij#1 - 1) + ij#0 - 1);               -- pivot column x_j x_i of each row
    ci := apply(toList CVNAMES, cInfo);                              -- (row, a, b) of each c
    ccol := apply(ci, t -> (t#0, 4*(t#1 - 1) + t#2 - 1));
    dirs := {}; tans := {};
    for a from 1 to 4 do for b from 1 to 4 do if a != b then (
        D := apply(6, r -> (d := new MutableList from toList(16 : 0_Fp);
            for i from 1 to 4 do for j from 1 to 4 do (x := R0#r#(4*(i-1)+j-1);
                if x != 0 then (if i == a then d#(4*(b-1)+j-1) = d#(4*(b-1)+j-1) + x;
                                if j == a then d#(4*(i-1)+b-1) = d#(4*(i-1)+b-1) + x));
            toList d));
        del := apply(6, r -> (v := D#r; for s from 0 to 5 do (f := (D#r)#(pc#s) / (R0#s)#(pc#s);
            if f != 0 then v = v - apply(R0#s, y -> f*y)); v));
        tau := apply(ccol, rc -> del#(rc#0)#(rc#1));
        outside := any(6, r -> any(16, k -> del#r#k != 0 and not member((r, k), ccol) and not member(k, pc)));
        if outside then null else if false then pr("gauge x" | toString a | " -> x" | toString a | " + t x" | toString b | ": leaves the chart, skipped")
        else if any(tau, x -> x != 0) then (dirs = append(dirs, (a, b)); tans = append(tans, tau)));
    slice := {};
    if #tans > 0 then (
        M := matrix(Fp, tans); rk := rank M; cur := 0;
        for k from 0 to #CV - 1 do if cur < rk and rank M_(slice | {k}) > cur then (slice = append(slice, k); cur = cur + 1));
    pr("gauge directions " | toString dirs | "; rank " | toString(#slice) | "; slice c = 0: " | toString apply(slice, k -> (CVNAMES#k)));
    cT := take(gens Tp, #CV);
    Ym := matrix apply(4, s -> apply(48, R -> if member(R, piv) or not allowedY#s#R then 0_Tp else Tp_("y_" | toString(48*s + R + 1))));
    usedY := unique flatten apply(flatten entries Ym, x -> support x);
    yv := select(drop(gens Tp, #CV), v -> toString v != "w");
    I := ideal flatten entries ((sub(sig, Tp) + Ym) * S3) + ideal select(yv, v -> not member(v, usedY)) + ideal(cT_slice);
    fixv := apply(fixvals, a -> promote(a, Fp));
    I = I + ideal apply(ZERO, k -> cT#(k - 1));
    if any(ZERO, k -> member(k - 1, slice)) then pr "WARNING: a ZERO c is in the gauge slice";
    pr("ZERO " | toString apply(ZERO, k -> CVNAMES#(k-1)));
    if any(FIX, k -> member(k - 1, slice)) then pr "WARNING: a fixed c is in the gauge slice";
    I = I + ideal apply(#FIX, i -> cT#(FIX#i - 1) - (fixv#i)_Tp);
    pr("FIXED " | toString apply(FIX, k -> CVNAMES#(k-1)) | " := " | toString fixvals);
    pr("#c " | toString(#CV - #slice) | "  #Y " | toString(#usedY) | "  #eqs " | toString(numgens I) | ", setup " | toString(cpuTime() - t0) | " s");
    if instance(EXTRA, Function) then I = I + EXTRA(Tp, cT);
    I = trim I;
    pr("gb: " | toString(numcols gens gb I) | " elements, codim " | toString codim I | ", " | toString(cpuTime() - t0) | " s");
    IDEAL = I; CTV = cT; YV = yv; d := dim I;
    pr("PTDIM " | toString d | " degree " | toString(if d >= 0 then degree I else 0) | ", " | toString(cpuTime() - t0) | " s");
    if d == 0 then (
        mp := minimalPrimes I;
        pr("points (primes) " | toString(#mp) | ", " | toString(cpuTime() - t0) | " s");
        for P in mp do (
            G := gb P;
            pr("PT degree " | toString degree P);
            cvals := apply(#CV, k -> (cT#k) % P);
            pr("   CVALS " | toString cvals);
            pr("   c-part: " | toString select(flatten entries mingens P, f -> any(cT, c -> member(c, support f))))));
    pr("PTVERDICT dim " | toString d | " " | toString(cpuTime() - t0) | " s"))
