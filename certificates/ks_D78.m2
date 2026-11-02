-- ks_D78.m2 (2026-11-02): exact KS certificates for D7 and D8, and exact degree-3 flatness of D8 over Q(u,v,s).
load "ks_lib.m2";
pr = x -> (stderr << x << endl);
PAIRS = {{1,2},{1,3},{1,4},{2,3},{2,4},{3,4}};
KQrels = q -> apply(6, r -> {(1, PAIRS#r#1, PAIRS#r#0), (-q#r, PAIRS#r#0, PAIRS#r#1)});
-- D7 (untwisted branch b0031): Q = (1/u, v, 1/v, u, u, v)
U7 = frac(QQ[u, v, t1, t2, t3]);
rl = KQrels {1/u, v, 1/v, u, u, v};
rl = replace(1, rl#1 | {(-t1, 4, 4)}, rl); rl = replace(2, rl#2 | {(-t2, 3, 3)}, rl); rl = replace(5, rl#5 | {(-t3, 1, 1)}, rl);
R7 = relMatrix(U7, rl);
pr("D7 generic rank [RV;VR] = " | toString rank bigM R7 | " (want 44)");
pr ksCert("D7", R7, {3/2, 5/7, 2, -3, 7/5});
pr ksCert("D7", R7, {-4/3, 9/2, 1/3, 5, -2});
-- D8 over the whole branch, from kuranishi/jobs_pt/b0028_fam.m2 (component over Q(a1,a2), saturated by t1 = c_3):
-- RELS of b0028 with c_13 = c_15 = 1 (t2 = t3 = -1) and
--   c3 = -2 a2 s/a1, c7 = a2 s/a1, c16 = -(a2/a1^2) s^2, c10 = c16/(c16+a2), c9 = -a1 s/(c16+a2), c6 = a1 c10, c5 = a2^2 c9/a1^3
U8 = frac(QQ[a1, a2, s]);
c16 = -(a2/a1^2)*s^2; c10 = c16/(c16 + a2); c9 = -a1*s/(c16 + a2);
cv = {0, 0, -2*a2*s/a1, 0, a2^2*c9/a1^3, a1*c10, a2*s/a1, 0, c9, c10, s, 0, 1, 0, 1, c16};
c = k -> cv#(k-1);
RELS8 = {{c 1,(1+c 4),0,0,1,c 2,0,0,0,0,0,c 3,0,0,0,0}, {0,0,(-a1+c 6),0,0,0,c 5,0,a2,0,0,0,0,0,0,0},
  {0,0,0,(-a2+c 8),0,0,0,c 7,0,0,0,0,a1,0,0,0}, {0,0,c 9,0,0,0,(-1+c 10),0,0,a1,0,0,0,0,0,0},
  {0,0,0,c 11,0,0,0,(-a1+c 12),0,0,0,0,0,1,0,0}, {c 13,c 14,0,0,0,c 15,0,0,0,0,0,(-a2+c 16),0,0,1,0}};
R8 = matrix apply(RELS8, r -> apply(r, x -> x_U8));
pr("D8 generic rank [RV;VR] = " | toString rank bigM R8 | " (want 44): exact degree-3 flatness over Q(u,v,s)");
pr ksCert("D8", R8, {5, 7, 3/2});
pr ksCert("D8", R8, {-3/2, 11/4, 2/3});
-- write the relations, normalised (x_j x_i coefficient 1), for the Magma file / the paper
R8n = matrix apply(6, r -> (p := 4*(PAIRS#r#1 - 1) + PAIRS#r#0 - 1; apply(16, k -> R8_(r, k) / R8_(r, p))));
mono = k -> "x" | toString(k//4 + 1) | "*x" | toString(k%4 + 1);
relStr = r -> demark(" + ", apply(select(16, k -> R8n_(r, k) != 0), k -> "(" | toString(R8n_(r, k)) | ")*" | mono k));
txt = "// NookD8full: D8 (b0028 triple, q12 = -1) over Q(u,v,s) [u = a1, v = a2], branch Q = (-1, u/v, v/u, 1/u, u, v),\n" |
  "// torus-normalised t2 = t3 = -1 (x4x3 = q34 x3x4 + t2 x2^2 + t3 x1^2), t1 = 2 v s/u (x2x1 = -x1x2 + t1 x3x4).\n" |
  "// Generic component of the fixed-coordinate Kuranishi fibre (kuranishi/jobs_pt/b0028_fam.m2); certificates/ks_D78.m2, 2026-11-02.\n" |
  "B := Rationals();\nF0 := B;\nF1<a1> := FunctionField(F0);\nF2<a2> := FunctionField(F1);\nF3<s> := FunctionField(F2);\nK := F3;\n" |
  "FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);\nRels := [\n" | demark(",\n", apply(6, r -> "  " | relStr r)) | "\n];\n" |
  "Eta := [ K!1, K!1, K!1, K!1 ];  // placeholder: eta is recomputed from omega\nTwisted := false;\nAlg := <K, FA, Rels, [x1,x2,x3,x4]>;\n";
"../families/magma/NookD8full.m" << txt << close;
pr "D8 relations (normalised):"; scan(6, r -> pr("  " | relStr r));
