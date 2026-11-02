-- kur_gen_lib.m2 (2026-10-30, Nookala §4): the relative Kuranishi scheme of kur_lib.m2 at a RANDOM point of the branch
-- torus, over ZZ/p, with the unipotent GL4 gauge fixed by a slice.  Load after kur_lib.m2 (buildS3, PAIRS, pr).
--  * generic point: u (and z, a primitive N-th root mod p) := random values.  den = u-monomials * pivot minor becomes a
--    nonzero constant -> no saturation.  For classes with weight-0 c's (one per relation: the 7 OOM / unfinished classes)
--    this loses nothing: rescaling a row and shifting its weight-0 c absorbs any change of u, so near the chart the
--    scheme is (u-torus) x (fibre).  Otherwise only components dominating the branch are seen.
--  * gauge: x_a -> x_a + t x_b.  Tangent at c = 0 (chart-normalised); kept iff it lies in the c-coordinates.  Slice:
--    c_k = 0 for a greedy set of c's on which the tangents have full rank (transversal at c = 0).
--  * probabilistic (one prime, one point); run two seeds to compare.
pr = x -> (print x; stdio << flush);
cInfo = s -> (w := separate(" ", s); (value substring(1, w#1) - 1, value substring(1, 1, w#2), value substring(3, 1, w#2)));
runGen = (p, seed) -> (
    t0 := cpuTime(); setRandomSeed seed;
    if not isPrime p then error "p is not prime";
    Fp := ZZ/p;
    zp := {};
    if CYCN > 2 then (
        if p % CYCN != 1 then error "need p = 1 mod N";
        cp := cyc0_0; g := 2;
        while (z0 := (g_Fp)^((p-1)//CYCN); (map(Fp, A0, {z0} | toList(#gens A0 - 1 : 1_Fp))) cp != 0) do g = g + 1;
        zp = {(g_Fp)^((p-1)//CYCN)});
    uv := apply(#UV, i -> (r := 0_Fp; while r == 0 do r = random Fp; r));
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
    yv := drop(gens Tp, #CV);
    I := ideal flatten entries ((sub(sig, Tp) + Ym) * S3) + ideal select(yv, v -> not member(v, usedY)) + ideal(cT_slice);
    pr("#c " | toString(#CV - #slice) | "  #Y " | toString(#usedY) | "  #eqs " | toString(numgens I) | ", setup " | toString(cpuTime() - t0) | " s");
    I = trim I;
    pr("gb: " | toString(numcols gens gb I) | " elements, codim " | toString codim I | ", " | toString(cpuTime() - t0) | " s");
    mp := minimalPrimes I;
    pr("components " | toString(#mp) | ", " | toString(cpuTime() - t0) | " s");
    for P in mp do (
        cz := all(cT, c -> c % P == 0);
        meets0 := (P + ideal gens Tp) != ideal(1_Tp);
        pr("COMP fibre dim " | toString(dim P) | " (+ " | toString(#slice) | " gauge + " | toString(#UV) | " u) c_identically0 " | toString cz | " meets_t0 " | toString meets0);
        pr("   c-part: " | toString select(flatten entries mingens P, f -> any(cT, c -> member(c, support f)))));
    pr("KURVERDICT DONE " | toString(#mp) | " " | toString(cpuTime() - t0) | " s"));
