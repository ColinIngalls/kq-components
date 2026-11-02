-- d8_family.m2 (2026-11-02): explicit D8 (b0028 triple) over Q(s) at the branch point u = (5,7), t2 = t3 = 1 (torus),
-- from the deg-4 component of kuranishi/jobs_pt/b0028_t1_z4_8_12 (exact over QQ; parametrisation checked in d8_param_check.m2).
-- Writes magma/NookD8.m (Magma, over Q(s)) and checks the Hilbert function 1,4,10,20,35,56 at rational s.
pr = x -> (stderr << x << endl);
F = frac(QQ[s]);
c16 = -7*s^2/25; c10 = c16/(c16+7); c9 = -5*s/(c16+7);
cv = {0, 0, -14*s/5, 0, 49*c9/125, 5*c10, 7*s/5, 0, c9, c10, s, 0, 1, 0, 1, c16};
u1 = 5_F; u2 = 7_F; c = k -> cv#(k-1);
-- b0028 RELS (as in kuranishi/jobs/b0028.m2): entry k = coefficient of x_(k//4+1) x_(k%4+1)
RELS = {{c 1,(1+c 4),0,0,1,c 2,0,0,0,0,0,c 3,0,0,0,0}, {0,0,(-u1+c 6),0,0,0,c 5,0,u2,0,0,0,0,0,0,0},
  {0,0,0,(-u2+c 8),0,0,0,c 7,0,0,0,0,u1,0,0,0}, {0,0,c 9,0,0,0,(-1+c 10),0,0,u1,0,0,0,0,0,0},
  {0,0,0,c 11,0,0,0,(-u1+c 12),0,0,0,0,0,1,0,0}, {c 13,c 14,0,0,0,c 15,0,0,0,0,0,(-u2+c 16),0,0,1,0}};
RELS = apply(RELS, r -> apply(r, x -> x_F));
-- normalise each row so that the x_j x_i coefficient (pivot, j > i) is 1
PAIRS = {{1,2},{1,3},{1,4},{2,3},{2,4},{3,4}};
RELS = apply(6, r -> (p := 4*(PAIRS#r#1 - 1) + PAIRS#r#0 - 1; apply(RELS#r, x -> x / (RELS#r#p))));
mono = k -> "x" | toString(k//4 + 1) | "*x" | toString(k%4 + 1);
relStr = r -> demark(" + ", apply(select(16, k -> r#k != 0), k -> "(" | toString(r#k) | ")*" | mono k));
pr "D8 relations over Q(s):";
scan(RELS, r -> pr("  " | relStr r));
hdr = "// NookD8: D8 (b0028 triple, q12 = -1) over Q(s), at the branch point u = (5,7), RELS c_13 = c_15 = 1 (torus normalisation; t2 = t3 = -1 in x4x3 = q34 x3x4 + t2 x2^2 + t3 x1^2);\n" |
  "// exact component of the fixed-coordinate Kuranishi fibre (families/d8_family.m2, 2026-11-02); RELS coordinate c_3 = -14 s/5, i.e. t1 = 14 s/5 in x2x1 = -x1x2 + t1 x3x4.\n" |
  "B := Rationals();\nF0 := B;\nF1<s> := FunctionField(F0);\nK := F1;\nFA<x1,x2,x3,x4> := FreeAlgebra(K, 4);\nRels := [\n" |
  demark(",\n", apply(RELS, r -> "  " | relStr r)) | "\n];\n" |
  "Eta := [ K!1, K!1, K!1, K!1 ];  // placeholder: eta is recomputed from omega\nTwisted := false;\nAlg := <K, FA, Rels, [x1,x2,x3,x4]>;\n";
"magma/NookD8.m" << hdr << close;
-- Hilbert function at rational s (hfLin from ../certificates/ore_forms_D7.m2)
hfLin = (n, rels, dmax) -> apply(dmax + 1, d -> (
    if d < 2 then n^d else (
        rows := flatten apply(rels, r -> flatten apply(d - 1, i -> apply(n^(d-2), m -> (
            pre := m // n^(d-2-i); post := m % n^(d-2-i);
            apply(r, ct -> (ct#0, pre * n^(d-i) + (ct#1) * n^(d-2-i) + post))))));
        M := mutableMatrix(QQ, #rows, n^d);
        for k from 0 to #rows - 1 do for ct in rows#k do M_(k, ct#1) = M_(k, ct#1) + ct#0;
        n^d - rank matrix M)));
for s0 in {3/2, -7/3, 11} do (
    ev := x -> (sub(numerator x, {(ring numerator x)_0 => s0}) / sub(denominator x, {(ring denominator x)_0 => s0}));
    rl := apply(RELS, r -> apply(select(16, k -> r#k != 0), k -> (lift(ev(r#k), QQ), k)));
    pr("s = " | toString s0 | ": Hilbert function 0..5 = " | toString hfLin(4, rl, 5) | "  (want 1,4,10,20,35,56)"));
