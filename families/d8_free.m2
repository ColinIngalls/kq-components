-- d8_free.m2: D8 with its three parameters free (t2, t3 not normalised to -1).  Degree-three rank over Q(u,v,t1,t2,t3)
-- is 44 (flat), and t2 = t3 = -1, t1 = 2vs/u gives the relations over Q(u,v,s).  Relations as in the review script's
-- check_d8 (code_for_repo).   usage: M2 --script d8_free.m2
pr = x -> (stderr << x << endl);
K = frac(QQ[u,v,s,t1,t2,t3]);
rels = (t1, t2, t3) -> (
    m := t1*t2/(2*v); n := t1*t3/(2*v); r := m*n;
    -- each relation: {(k,l) => coefficient of x_k x_l}, sum = 0
    {{(2,1) => 1_K, (1,2) => 1_K, (3,4) => -t1},
     {(3,1) => 1_K, (1,3) => -u/(v*(1-r)), (2,3) => m/(u*(1-r))},
     {(4,1) => 1_K, (1,4) => -v/u, (2,4) => -v*m/u},
     {(3,2) => 1_K, (2,3) => -1/(u*(1-r)), (1,3) => u*n/(v*(1-r))},
     {(4,2) => 1_K, (2,4) => -u, (1,4) => -u*n},
     {(4,3) => 1_K, (3,4) => -v*(1+r), (1,1) => -t3, (2,2) => -t2}});
rank3 = R -> (
    M := mutableMatrix(K, 48, 64);
    for i from 0 to 5 do for c in R#i do (
        (k, l) := toSequence(c#0); x := c#1;
        for a from 0 to 3 do (
            M_(4*i+a, 16*(k-1)+4*(l-1)+a) = x;          -- R (x) V
            M_(24+4*i+a, 16*a+4*(k-1)+(l-1)) = x));     -- V (x) R
    rank matrix M);
free = rels(t1, t2, t3);
pr "D8 with t1, t2, t3 free:";
scan(free, R -> pr("  " | toString R));
pr("rank over Q(u,v,t1,t2,t3) = " | toString rank3 free | "  (want 44)");
spec = rels(2*v*s/u, -1_K, -1_K);
-- the relations of Remark 7.5.3 as printed (all six)
paper = {{(2,1) => 1_K, (1,2) => 1_K, (3,4) => -2*v*s/u},
         {(3,1) => 1_K, (1,3) => -u^3/(v*(u^2-s^2)), (2,3) => -s/(u^2-s^2)},
         {(4,1) => 1_K, (1,4) => -v/u, (2,4) => v*s/u^2},
         {(3,2) => 1_K, (2,3) => -u/(u^2-s^2), (1,3) => -u^2*s/(v*(u^2-s^2))},
         {(4,2) => 1_K, (2,4) => -u, (1,4) => s},
         {(4,3) => 1_K, (3,4) => -v*(1+s^2/u^2), (1,1) => 1_K, (2,2) => 1_K}};
asSet = R -> set apply(R, c -> (c#0, c#1));
differ = select(6, i -> asSet(spec#i) =!= asSet(paper#i));
pr("t2 = t3 = -1 against Remark 7.5.3, relations that differ (0-based): " | toString differ);
