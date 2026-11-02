-- ore_lib.m2 (2026-11-01, Nookala final handoff Item O): iterated-Ore-extension search for quadratic algebras on x1..x4.
-- Relations: list of {i, j, q, f} meaning x_j x_i = q x_i x_j + f (f = NC polynomial = HashTable word => coef, words = lists).
-- For an order ord (a permutation of 1..4) the algebra is K[x_{ord_1}][x_{ord_2}; s, d]... iff every relation can be written
-- x_b x_a = c x_a x_b + g with pos a < pos b and all letters of g before b (admissible), and the degree-3 overlaps
-- x_c x_b x_a (pos a < b < c) resolve (diamond lemma).  The overlap at (c, b, a) is exactly the condition that
-- sigma_c (x_a -> c_ca x_a) is an automorphism and delta_c (x_a -> g_ca) a sigma_c-derivation on the relation (b, a).
pr = x -> (print x; stdio << flush);
npAdd = (P, Q) -> (H := new MutableHashTable from P; for k in keys Q do H#k = (if H#?k then H#k else 0) + Q#k;
    new HashTable from select(pairs H, kv -> kv#1 != 0));
npScale = (c, P) -> if c == 0 then new HashTable else applyValues(P, v -> c * v);
npMul = (P, Q) -> (H := new MutableHashTable;
    for a in pairs P do for b in pairs Q do (w := a#0 | b#0; H#w = (if H#?w then H#w else 0) + a#1 * b#1);
    new HashTable from select(pairs H, kv -> kv#1 != 0));
npVar = (K, i) -> new HashTable from {{i} => 1_K};
-- rules for an order: returns null if not admissible, else HashTable (b, a) => (c, g)
oreRules = (rels, ord) -> (
    pos := new HashTable from apply(#ord, k -> ord#k => k);
    R := new MutableHashTable; ok := true;
    for r in rels do (
        (i, j, q, f) := toSequence r;
        (a, b, c, g) := if pos#i < pos#j then (i, j, q, f) else (j, i, 1/q, npScale(-1/q, f));
        if any(keys g, w -> any(w, l -> pos#l >= pos#b)) then ok = false;
        R#(b, a) = (c, g));
    if ok then new HashTable from R else null);
oreReduce = (R, ord, P) -> (
    pos := new HashTable from apply(#ord, k -> ord#k => k);
    done := new MutableHashTable; todo := new MutableHashTable from P;
    while #keys todo > 0 do (
        w := first keys todo; cf := todo#w; remove(todo, w);
        if cf == 0 then continue;
        k := position(toList(0 .. #w - 2), m -> pos#(w#m) > pos#(w#(m+1)));
        if k === null then done#w = (if done#?w then done#w else 0) + cf
        else (
            (c, g) := R#(w#k, w#(k+1));
            pre := take(w, k); post := drop(w, k + 2);
            add1 := (u, v) -> todo#u = (if todo#?u then todo#u else 0) + v;
            add1(pre | {w#(k+1), w#k} | post, cf * c);
            for kv in pairs g do add1(pre | kv#0 | post, cf * kv#1)));
    new HashTable from select(pairs done, kv -> kv#1 != 0));
-- overlap obstructions for an admissible order: list of ((c,b,a), difference)
oreOverlaps = (K, R, ord) -> (
    out := {};
    for ia from 0 to 3 do for ib from ia + 1 to 3 do for ic from ib + 1 to 3 do (
        a := ord#ia; b := ord#ib; c := ord#ic;
        (c1, g1) := R#(c, b); (c2, g2) := R#(b, a);
        L := npMul(npAdd(npScale(c1, new HashTable from {{b, c} => 1_K}), g1), npVar(K, a));
        Rt := npMul(npVar(K, c), npAdd(npScale(c2, new HashTable from {{a, b} => 1_K}), g2));
        D := oreReduce(R, ord, npAdd(L, npScale(-1, Rt)));
        if #keys D > 0 then out = append(out, ((c, b, a), D)));
    out);
-- full search; returns list of (ord, rules, obstructions)
oreSearch = (K, rels) -> (
    res := {};
    for ord in permutations {1, 2, 3, 4} do (
        R := oreRules(rels, ord);
        if R =!= null then res = append(res, (ord, R, oreOverlaps(K, R, ord))));
    res);
-- pretty printers
wordStr = w -> concatenate apply(w, l -> "x" | toString l);
npStr = P -> if #keys P == 0 then "0" else demark(" + ", apply(sort pairs P, kv -> "(" | toString kv#1 | ")" | wordStr kv#0));
printOre = (ord, R) -> (
    for k from 1 to 3 do (
        b := ord#k; earlier := take(ord, k);
        pr("  x" | toString b | ": sigma = " | demark(", ", apply(earlier, a -> "x" | toString a | " -> (" | toString((R#(b, a))#0) | ") x" | toString a))
            | ";  delta = " | demark(", ", apply(select(earlier, a -> #keys((R#(b, a))#1) > 0), a -> "x" | toString a | " -> " | npStr((R#(b, a))#1))))));
-- standard relations: q_ij for i<j from a list Q = {q12, q13, q14, q23, q24, q34}, extra terms ex = HashTable (i,j) => f
pairsIJ = {(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)};
mkRels = (K, Q, ex) -> apply(6, k -> (i := (pairsIJ#k)#0; j := (pairsIJ#k)#1;
    {i, j, Q#k, if ex#?(i, j) then ex#(i, j) else new HashTable}));
mono = (cf, w) -> new HashTable from {w => cf};
