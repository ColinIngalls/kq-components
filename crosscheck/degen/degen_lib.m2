-- degen_lib.m2 (2026-11-02): parameter-degeneration K_Q screen (job 4).  Family relations FAMRELS: 6 lists of (coef, a, b),
-- coef rational in A = QQ[z, params]; z is mapped to a root of unity in Kz (or ignored).
pr = x -> (stderr << x << endl);
rndQ = () -> (r := 0; while r == 0 do r = random(-30, 30) / random(1, 13); r);
-- exact limit of the row space of M (6 x 16 over Kz[e]) as e -> 0
limitSpace = M -> (S := ring M; e := S_0; Kf := coefficientRing S;
    rows := apply(6, i -> M^{i});
    val := r -> min apply(flatten entries r, f -> if f == 0 then infinity else min apply(terms f, t -> (degree t)#0));
    norm := r -> (v := val r; if v === infinity then error "zero row"; matrix apply(flatten entries r, f -> {f // e^v}));
    rows = apply(rows, r -> transpose norm r);
    at0 := r -> sub(r, e => 0);
    for it from 1 to 200 do (
        M0 := matrix apply(rows, r -> flatten entries at0 r);
        if rank M0 == 6 then return sub(M0, Kf);
        lam := flatten entries (gens ker transpose sub(M0, Kf))_{0};
        k := position(lam, x -> x != 0);
        nr := sum(6, i -> lam#i * rows#i);
        rows = replace(k, transpose norm nr, rows));
    error "limitSpace: no convergence");
PAIRS = {{1,2},{1,3},{1,4},{2,3},{2,4},{3,4}};
-- if the row space W (6 x 16 over a field) is a K_Q, return the q_ij (x_j x_i = q_ij x_i x_j), else null
kqOf = W -> (Kf := ring W; I16 := id_(Kf^16); qs := {};
    for P in PAIRS do (i := P#0 - 1; j := P#1 - 1; cij := 4*i + j; cji := 4*j + i;
        VP := I16^{cij, cji};
        if rank(W || VP) != 7 then return null;               -- dim(W cap V_P) = 1
        if rank(W || I16^{cij}) != 7 or rank(W || I16^{cji}) != 7 then return null;
        -- the vector in W cap V_P
        lam := (gens ker transpose(W || VP))_{0}; v := flatten entries ((transpose lam^{0..5}) * W);
        if v#cji == 0 or v#cij == 0 then return null;
        qs = append(qs, -v#cij / v#cji));
    qs);
runScreen = (A, FAMRELS, np, ntrials, seed) -> (
    setRandomSeed seed; found := 0; skipped := 0;
    for trial from 1 to ntrials do (
        w := {0} | apply(3, i -> random(-3, 3));
        m := apply(np, i -> (r := random 4; if r < 2 then 0 else random(-2, 2)));
        p0 := apply(np, i -> rndQ());
        unip := null;
        if #BLOCKS > 0 and random 2 == 0 then (b := BLOCKS#0; ij := if random 2 == 0 then (b#0, b#1) else (b#1, b#0);
            unip = (ij#0, ij#1, rndQ(), random(-1, 1)));
        q := try limitQ(A, FAMRELS, np, w, m, p0, unip) else (skipped = skipped + 1; null);
        if q =!= null then (found = found + 1;
            if found <= 25 then pr(LABEL | " K_Q limit: w = " | toString w | ", m = " | toString m | ", unipotent " | toString unip |
                ", q = " | toString q)));
    pr(LABEL | ": " | toString found | " K_Q limits in " | toString ntrials | " random degenerations (" | toString skipped | " skipped: a denominator vanished at the random base point)"));

-- one degeneration: w (x-weights), m (parameter exponents), p0 (base values), unip = null or (i, j, a, k): x_i -> x_i + a e^k x_j
limitQ = (A, FAMRELS, np, w, m, p0, unip) -> (
    usez := Kz =!= QQ; S := Kz[e]; T := frac(QQ[zt, et]); zt := T_0; et := T_1;
    phi := map(T, A, {zt} | apply(np, k -> p0#k * et^(m#k)));
    G := mutableMatrix(T, 4, 4); for a from 0 to 3 do G_(a, a) = 1_T;
    if unip =!= null then G_(unip#0 - 1, unip#1 - 1) = unip#2 * et^(unip#3);
    G = matrix G;
    R := mutableMatrix(T, 6, 16);
    for r from 0 to 5 do for t in FAMRELS#r do R_(r, 4*(t#1 - 1) + t#2 - 1) = R_(r, 4*(t#1 - 1) + t#2 - 1) + (fa := promote(t#0, frac A); phi(numerator fa) / phi(denominator fa));
    R = matrix R * (G ** G);
    R = R * diagonalMatrix apply(16, k -> et^(w#(k // 4) + w#(k % 4) + 6));
    toS := map(S, ring numerator 1_T, {if usez then (Kz_0)_S else 0_S, S_0});
    Rs := matrix apply(6, r -> (d := lcm apply(flatten entries R^{r}, f -> denominator f);
        apply(flatten entries R^{r}, f -> toS(numerator(f * d)))));
    if any(6, r -> Rs^{r} == 0) then return null;
    W := try limitSpace Rs else null;
    if W === null or rank W < 6 then return null;
    kqOf W);
