-- kqscreen.m2 i (2026-10-29, Nookala §3 Task 3.1): interior K_Q points in maximal family i of fams.m2
-- (copied from ell22/cliffscreen).  K_Q condition, linear in R: no x_a^2 terms, and for each pair a<b the 6x2 block of
-- columns (x_a x_b, x_b x_a) has rank <= 1 (then R = sum of its intersections with the 6 spans).  K_Q condition is
-- S4-invariant, so no permutations needed when the Nakayama eigenvalues are distinct (repeated ones: flagged by hand).
fi = value(scriptCommandLine#1);
load "fams.m2";
f = FAMS#fi; N = f#1;
S = QQ[z, k, s1, s2, s3, p_1..p_12];
F = frac S;
M = matrix apply(f#2, r -> apply(r, c -> value(c) * 1_F));
M = matrix apply(numRows M, i -> (row := flatten entries M^{i}; l := lcm apply(row, c -> denominator c);
    apply(row, c -> sub(numerator(c * l), S) // sub(denominator(c * l), S))));
used = unique flatten apply(flatten entries M, e -> support e);
use S;
sq = flatten apply(numRows M, i -> apply(4, a -> M_(i, 5*a)));
mins = flatten flatten apply(4, a -> apply(toList(a+1..3), b -> flatten entries gens minors(2, M_{4*a+b, 4*b+a})));
cycl = n -> (q := z^n - 1_S; scan(select(toList(1..n-1), d -> n % d == 0), d -> q = q // cycl d); q);
I = ideal(sq | mins) + ideal cycl N;
nz = 1_S * product select(used, v -> v != z);
I = saturate(I, nz);
print("FAM " | f#0 | " N " | toString N | " vars " | toString used);
if I == ideal(1_S) then (print("   no interior K_Q point"); exit 0);
mp = minimalPrimes I;
nfree = #gens S - 1 - #(select(used, v -> v != z));
scan(mp, P -> (
    Q = S/P; FQ = frac Q; Mq = sub(M, FQ);
    r6 = rank Mq;
    -- q nonzero: both columns of each pair block nonzero mod P
    qnz = all(flatten apply(4, a -> apply(toList(a+1..3), b -> (Mq_{4*a+b} != 0 and Mq_{4*b+a} != 0))), x -> x);
    hd = "   HIT dim " | toString(dim P - nfree) | " rank " | toString r6 | " allq_nonzero " | toString qnz | ": " | toString flatten entries mingens P;
    print hd;
    if r6 == 6 then (
        -- the Q of the hit: for pair a<b relation x_b x_a - q_ab x_a x_b; q_ab = -M[.,ab]/M[.,ba] on the row where nonzero
        qs = flatten apply(4, a -> apply(toList(a+1..3), b -> (
            i := position(toList(0..5), i -> Mq_(i, 4*b+a) != 0);
            if i === null then "inf" else toString(-Mq_(i, 4*a+b) / Mq_(i, 4*b+a)))));
        print("      Q (q12,q13,q14,q23,q24,q34) = " | toString qs));
    ));
