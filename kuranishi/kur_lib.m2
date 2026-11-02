-- kur_lib.m2 (2026-10-29, Nookala §4): relative Kuranishi scheme of K_Q over a stratum branch; see make_kur.py.
-- pr = print + flush (stdout to a file is block-buffered: without the flush a log stays empty until the job ends)
pr = x -> (print x; stdio << flush);
w3 = (a, b, cc) -> 16*(a-1) + 4*(b-1) + (cc-1);
PAIRS = {{1,2},{1,3},{1,4},{2,3},{2,4},{3,4}};
buildS3 = (R, rels) -> (
    M := mutableMatrix(R, 48, 64); row := 0;
    for i from 0 to 5 do for cc from 1 to 4 do (
        for a from 1 to 4 do for b from 1 to 4 do M_(row, w3(a, b, cc)) = M_(row, w3(a, b, cc)) + rels#i#(4*(a-1)+b-1);
        row = row + 1);
    for i from 0 to 5 do for a from 1 to 4 do (
        for b from 1 to 4 do for cc from 1 to 4 do M_(row, w3(a, b, cc)) = M_(row, w3(a, b, cc)) + rels#i#(4*(b-1)+cc-1);
        row = row + 1);
    matrix M);
runKur = () -> (
    t0 := cpuTime();
    S3 := buildS3(T, RELS);
    -- sigma0: syzygies at c = 0 over the branch function field
    toA := map(A0, T, gens A0 | toList(#gens T - #gens A0 : 0));
    S30 := toA S3;
    sig := if cyc0 != ideal(0_A0) then sigmaCyc(S30) else sigmaFrac(S30);
    -- pivots: greedy columns with nonzero 4x4 minor
    piv := apply(4, s -> (ROWS#s)#(position(ROWS#s, R -> sig_(s, R) != 0)));  -- one pivot per homogeneous row
    contRun(t0, S3, sig, piv));
-- N > 2 (z mod a cyclotomic polynomial): frac of a quotient ring has no gcd in M2, so the homogeneous syzygies are
-- taken from syz over A0/cyc0 (first nonzero generator, lifted), and the kernel dimensions are checked mod p at a
-- random point (p = 1 mod N, z = a primitive N-th root of unity mod p).
sigmaCyc = S30 -> (
    p := 1000003; while not (isPrime p and p % CYCN == 1) do p = p + 1;
    Fp := ZZ/p; cp := cyc0_0; g := 2_Fp; zp := g^((p-1)//CYCN);
    ev := z0 -> map(Fp, A0, {z0} | apply(#gens A0 - 1, i -> random Fp));
    while (ev zp)(cp) != 0 do (g = g + 1; zp = g^((p-1)//CYCN));
    rnd := ev zp;
    kd := 48 - rank rnd S30;
    pr("syzygy dim at generic Q: " | toString kd | " (mod " | toString p | ")");
    if kd != 4 then (pr "KURVERDICT BAD_SYZYGY_DIM"; exit 0);
    R0 := A0/cyc0;
    matrix apply(4, s -> (
        if numRows S30^(ROWS#s) - rank rnd S30^(ROWS#s) != 1 then (pr "KURVERDICT BAD_HOMOG_SYZ"; exit 0);
        Z := syz transpose sub(S30^(ROWS#s), R0);
        j := position(toList(0..numColumns Z - 1), j -> Z_{j} != 0);
        v := apply(numRows Z, i -> lift(Z_(i, j), A0));
        apply(48, R -> (q := position(ROWS#s, x -> x == R); if q === null then 0_A0 else v#q)))));
sigmaFrac = S30 -> (
    FA := frac(A0/cyc0);
    K := ker transpose sub(S30, FA);
    pr("syzygy dim at generic Q: " | toString numgens K);
    if numgens K != 4 then (pr "KURVERDICT BAD_SYZYGY_DIM"; exit 0);
    -- homogeneous syzygies: row s supported on the rows of cubic weight w_s
    sig := matrix apply(4, s -> (Ks := ker transpose sub(S30^(ROWS#s), FA);
        if numgens Ks != 1 then (pr "KURVERDICT BAD_HOMOG_SYZ"; exit 0);
        v := flatten entries gens Ks; apply(48, R -> (p := position(ROWS#s, x -> x == R); if p === null then 0_FA else v#p))));
    sig = matrix apply(4, s -> (r := flatten entries sig^{s}; l := lcm apply(r, x -> denominator x);
        apply(r, x -> lift(numerator(x*l), A0) // lift(denominator(x*l), A0)))));
contRun = (t0, S3, sig, piv) -> (
    pr("pivots " | toString piv);
    fromA := map(T, A0, take(gens T, #gens A0));
    sigT := fromA sig;
    Ym := matrix apply(4, s -> apply(48, R -> if member(R, piv) or not allowedY#s#R then 0_T else T_("y_" | toString(48*s + R + 1))));
    nY := #select(flatten entries Ym, x -> x != 0);
    pr("#u " | toString(#UV) | "  #c " | toString(#CV) | "  #Y " | toString nY);
    Sg := sigT + Ym;
    eqs := flatten entries (Sg * S3);
    usedY := unique flatten apply(flatten entries Ym, x -> support x);
    I := ideal(eqs) + cyc + ideal select(drop(gens T, #gens A0 + #CV), v -> not member(v, usedY));  -- pivot y's = 0
    pivdet := fromA det sub(sig_piv, A0);  -- pivot minor (Y = 0 there)
    den := product(UV) * pivdet;
    I = saturate(I, den);
    pr("saturated, " | toString(cpuTime() - t0) | " s; codim " | toString codim I);
    mp := minimalPrimes I;
    pr("components " | toString(#mp) | ", " | toString(cpuTime() - t0) | " s");
    yv := drop(gens T, #gens A0 + #CV);
    for P in mp do (
        cz := all(CV, c -> c % P == 0);
        meets0 := (P + ideal(CV) + ideal(yv)) != ideal(1_T);
        imQ := eliminate(CV | yv, P);
        pr("COMP dim " | toString(dim P) | " dimImageQ " | toString(dim imQ - #CV - #yv) |
              " c_identically0 " | toString cz | " meets_t0 " | toString meets0);
        pr("   Q-restriction: " | toString flatten entries mingens imQ);
        pr("   c-part: " | toString select(flatten entries mingens P, g -> any(CV, c -> member(c, support g)))));
    pr("KURVERDICT DONE " | toString(#mp) | " " | toString(cpuTime() - t0) | " s"));
