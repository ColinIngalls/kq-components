-- screen.m2 (Item B, skew-form maximal families): diagonal 1-PS degenerations to K_Q in the eta-eigenbasis.
-- Relation r with principal pair {i,j}: a w_ij + b w_ji + sum c_kl w_kl.  Extra term weight = e_k + e_l - e_i - e_j.
-- (a) parameters FIXED (rho = 0): a diagonal 1-PS lambda(t) = t^w kills every extra term iff <w, wt> > 0 for all of them,
--     i.e. iff 0 is not in the convex hull of the extra weights; the limit is K_Q with q_ij = -a/b (x_j x_i = q_ij x_i x_j),
--     so the K_Q locus contains the image of the q-map: dim = rank of its Jacobian (random point).
-- z and K1.1 (k11: a root of X^d - kappa, a nonzero constant) are replaced by random rationals: they only enter as nonzero constants.
needsPackage "Polyhedra";
load "skew_data.m2";
pr = x -> (print x; stdio << flush);
setRandomSeed 11;
rnd = () -> (r := 0; while r == 0 do r = random(-40, 40) / random(1, 17); r);
WV = (i, j, k, l) -> (v := new MutableList from {0,0,0,0}; v#(k-1) = v#(k-1) + 1; v#(l-1) = v#(l-1) + 1;
    v#(i-1) = v#(i-1) - 1; v#(j-1) = v#(j-1) - 1; toList v);
results = {};
for F in SKEW do (
    (lab, st, N, ss, ps, hasz, rels, princ) := toSequence F;
    params := apply(ss | ps, getSymbol);
    wv := flatten apply(4, i -> apply(4, j -> (getSymbol "w")_(i+1, j+1)));
    T0 := QQ[{getSymbol "z", getSymbol "k11"} | params | wv, MonomialOrder => Lex];
    use T0; KK := frac T0;
    np := #params;
    pvars := take(drop(gens T0, 2), np);
    wvars := drop(gens T0, 2 + np);
    widx := (i, j) -> wvars#(4*(i-1) + (j-1));
    extras := {}; qs := new MutableHashTable;
    for r from 0 to 5 do (
        f := value rels#r;  f = f_KK;
        nf := numerator f; df := denominator f;
        (i, j) := toSequence princ#r;
        a := diff(widx(i, j), nf) / df; b := diff(widx(j, i), nf) / df;
        qs#(i, j) = -a / b;
        for k from 1 to 4 do for l from 1 to 4 do if not member({k, l}, {{i, j}, {j, i}}) then (
            c := diff(widx(k, l), nf);
            if c != 0 then extras = append(extras, (r, {k, l}, WV(i, j, k, l), c / df))));
    wts := unique apply(extras, e -> e#2);
    zeroIn := if #wts == 0 then false else contains(convexHull transpose matrix wts, transpose matrix {{0,0,0,0}});
    -- q-map at a random point (z, k11 random constants)
    pt := apply(2 + np, k -> rnd());
    phi := map(QQ, T0, pt | toList(16 : 0));
    ev := g -> if ring g === KK then phi(numerator g) / phi(denominator g) else phi g;
    Qlist := apply({(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)}, ij -> qs#ij);
    J := matrix apply(Qlist, q -> apply(pvars, x -> ev(diff(x, numerator q) * denominator q - numerator q * diff(x, denominator q)) / ev((denominator q)^2)));
    rk := rank J;
    pr(lab | " (stratum " | toString st | ", N " | toString N | ", " | toString np | " params): extra weights " | toString wts
        | ";  0 in conv: " | toString zeroIn | ";  rank q-map " | toString rk
        | (if not zeroIn then "  => K_Q limit with parameters fixed, q-locus dim >= " | toString rk else "  => needs parameter degeneration"));
    results = append(results, (lab, st, wts, zeroIn, rk)));
