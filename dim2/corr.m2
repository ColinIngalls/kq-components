-- corr.m2 (2026-10-31, Nookala D2.2 step 3): corrected-family test, mod p at a random point (CONJECTURAL = almost surely).
-- For a class and a subset S' of its nonzero live weights:
--   Q := random point of the component of Tbar_{S'} through the branch (coset Q0 * subtorus perp to the live characters),
--   t := random nonzero values on ALL unit terms of the weights in S',
--   c := free coefficients on all unit terms of the weights w in N-span(S') \ S' that are among the 31 weights (or w = 0
--        if 0 is a nontrivial combination),
--   flat <=> some sigma = sigma0 + Y (Y = 0 on the 4 pivot columns of the K_Q syzygies) has sigma S3 = 0.
-- A solution at random (Q, t) <=> a corrected family over a dense open of the coset x t-space (equivariance makes the
-- c's weight-homogeneous functions of t).  If none: retry on the subcosets Tbar_{S' + w} for single extra weights w.
-- usage: M2 --script corr.m2 <class index 1..> [seed]
load "../kuranishi/kur_lib.m2"; load "d2_data.m2";
args = drop(scriptCommandLine, 1);
CI = value args#0; SEED = if #args > 1 then value args#1 else 1;
setRandomSeed SEED;
p = 1000033;                                   -- p = 1 mod 3 (N = 3 classes) and mod 2
Fp = ZZ/p;
pidx = (i, j) -> position(PAIRS, x -> x == {i, j});
chars = g -> select(apply(select(4, l -> g#l >= 0), l -> (
        v := new MutableList from toList(6 : 0);
        for k from 0 to 3 do if k != l and g#k != 0 then (
            if k < l then v#(pidx(k+1, l+1)) = v#(pidx(k+1, l+1)) + g#k else v#(pidx(l+1, k+1)) = v#(pidx(l+1, k+1)) - g#k);
        toList v)), v -> any(v, x -> x != 0));
evch = (q, v) -> product(6, r -> (q#r)^(v#r));
liveAt = q -> select(GAMMAS, g -> g != {0,0,0,0} and all(chars g, v -> evch(q, v) == 1));
wtOf = (r, k, l) -> apply(4, m -> (if m+1 == k then 1 else 0) + (if m+1 == l then 1 else 0)
        - (if m+1 == (PAIRS#r)#0 then 1 else 0) - (if m+1 == (PAIRS#r)#1 then 1 else 0));
ALLT = flatten flatten apply(6, r -> apply(4, k -> apply(toList(k+1..4), l -> (r, k+1, l))));
unitTerms = g -> select(ALLT, t -> wtOf t == g);
addv = (a, b) -> apply(a, b, plus);
nspan = Sp -> (                                  -- sums of 1..4 elements of S' (with repetition)
    S := set{}; fr := set{{0,0,0,0}};
    for n from 1 to 4 do (fr = set flatten apply(toList fr, v -> apply(Sp, g -> addv(v, g))); S = S + fr);
    S);
randnz = () -> (r := 0_Fp; while r == 0 do r = random Fp; r);
rootN = N -> (if N == 1 then 1_Fp else if N == 2 then -1_Fp else (
    g := 2; while (z := (g_Fp)^((p-1)//N); any(toList(1..N-1), k -> z^k == 1)) do g = g + 1; z));
cl = CL#(CI - 1); BR = cl#0; NN = cl#1; DIMB = cl#2; RHO = cl#3; EE = cl#4; SS = cl#5;
z = rootN NN;
Q0 = null;
while (u0 := apply(DIMB, i -> randnz()); Q0 = apply(6, r -> z^(RHO#r) * product(DIMB, i -> (u0#i)^((EE#r)#i)));
       set liveAt Q0 =!= set SS) do ();
pr("=== CLASS b" | toString BR | " N " | toString NN | " S " | toString SS);
-- random point of the component of Tbar_{Sp} through Q0
cosetPoint = Sp -> (
    L := flatten apply(Sp, chars);
    if #L == 0 then return (apply(Q0, x -> x * randnz()), 6);
    K := gens ker matrix(ZZ, L);                  -- 6 x m, columns = cocharacters
    m := numcols K;
    v := apply(m, i -> randnz());
    (apply(6, r -> Q0#r * product(m, i -> (v#i)^(K_(r, i)))), m));
-- the test at a point Q with base terms (values) + correction terms (variables)
flatTest = (Q, base, corr) -> (
    ny := 4*48; nc := #corr;
    R := Fp[c_1..c_(max(nc,1)), y_1..y_ny];
    rels := apply(6, r -> (v := new MutableList from toList(16 : 0_R);
        (i, j) := toSequence PAIRS#r;
        v#(4*(j-1) + i-1) = 1_R; v#(4*(i-1) + j-1) = -(Q#r)_R; v));
    for t in base do (rels#(t#0))#(4*(t#1-1) + t#2-1) = (rels#(t#0))#(4*(t#1-1) + t#2-1) + (randnz())_R;
    for k from 0 to nc-1 do (t := corr#k; (rels#(t#0))#(4*(t#1-1) + t#2-1) = (rels#(t#0))#(4*(t#1-1) + t#2-1) + R_k);
    rels = apply(rels, toList);
    S3 := buildS3(R, rels);
    S30 := sub(S3, apply(gens R, x -> x => 0));
    S30 = sub(S30, Fp);
    -- sigma0 from K_Q at the same Q (no terms)
    relsQ := apply(6, r -> (v := new MutableList from toList(16 : 0_Fp); (i, j) := toSequence PAIRS#r;
        v#(4*(j-1) + i-1) = 1_Fp; v#(4*(i-1) + j-1) = -(Q#r); toList v));
    SQ := buildS3(Fp, relsQ);
    Kk := transpose gens ker transpose SQ;        -- 4 x 48
    if numrows Kk != 4 then return "BAD_SYZ_DIM";
    piv := {}; for cc from 0 to 47 do if #piv < 4 and rank Kk_(piv | {cc}) > #piv then piv = append(piv, cc);
    sig0 := (inverse Kk_piv) * Kk;
    Y := matrix apply(4, s -> apply(48, cc -> if member(cc, piv) then 0_R else y_(48*s + cc + 1)));
    I := ideal flatten entries ((sub(sig0, R) + Y) * S3);
    if nc == 0 then I = I + ideal(c_1);
    if I == ideal(1_R) then return "NOFLAT";
    cz := (I + ideal(apply(nc, k -> R_k))) != ideal(1_R);   -- does c = 0 (naive) work at this point?
    "FLAT soldim " | toString(dim I - 16) | " naive_ok " | toString cz);
subsetsOf = L -> flatten apply(toList(0..#L), k -> subsets(L, k));
for Sp in subsetsOf SS do (
    t0 := cpuTime();
    (Q, m) := cosetPoint Sp;
    base := flatten apply(Sp, unitTerms);
    ns := nspan Sp;
    cw := select(toList ns, w -> not member(w, Sp) and (member(w, GAMMAS)) and (w != {0,0,0,0} or true));
    -- w = 0 only if a nontrivial combination (it is in ns only then, since ns has sums of >= 1 elements)
    corr := flatten apply(cw, unitTerms);
    res := flatTest(Q, base, corr);
    pr("CORR b" | toString BR | " S'=" | toString Sp | " cosetdim " | toString m | " corrW " | toString cw | " #c " | toString(#corr)
        | " -> " | res | "  (" | toString(cpuTime() - t0) | " s)");
    if res == "NOFLAT" then for w in SS do if not member(w, Sp) then (
        (Q2, m2) := cosetPoint(append(Sp, w));
        if m2 >= m then continue;
        ns2 := nspan Sp; cw2 := select(toList ns2, x -> not member(x, Sp) and member(x, GAMMAS));
        r2 := flatTest(Q2, base, flatten apply(cw2, unitTerms));
        pr("   sub: + live " | toString w | " (cosetdim " | toString m2 | ", live " | toString liveAt Q2 | ") -> " | r2)));
pr "ALLDONE";
