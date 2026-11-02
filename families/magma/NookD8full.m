// NookD8full: D8 (b0028 triple, q12 = -1) over Q(u,v,s) [u = a1, v = a2], branch Q = (-1, u/v, v/u, 1/u, u, v),
// torus-normalised t2 = t3 = -1 (x4x3 = q34 x3x4 + t2 x2^2 + t3 x1^2), t1 = 2 v s/u (x2x1 = -x1x2 + t1 x3x4).
// Generic component of the fixed-coordinate Kuranishi fibre (kuranishi/jobs_pt/b0028_fam.m2); certificates/ks_D78.m2, 2026-11-02.
B := Rationals();
F0 := B;
F1<a1> := FunctionField(F0);
F2<a2> := FunctionField(F1);
F3<s> := FunctionField(F2);
K := F3;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  (1)*x1*x2 + (1)*x2*x1 + ((-2*a2*s)/a1)*x3*x4,
  ((-a1^3)/(a1^2*a2-a2*s^2))*x1*x3 + ((-s)/(a1^2-s^2))*x2*x3 + (1)*x3*x1,
  ((-a2)/a1)*x1*x4 + (a2*s/a1^2)*x2*x4 + (1)*x4*x1,
  ((-a1^2*s)/(a1^2*a2-a2*s^2))*x1*x3 + ((-a1)/(a1^2-s^2))*x2*x3 + (1)*x3*x2,
  (s)*x1*x4 + (-a1)*x2*x4 + (1)*x4*x2,
  (1)*x1*x1 + (1)*x2*x2 + ((-a1^2*a2-a2*s^2)/a1^2)*x3*x4 + (1)*x4*x3
];
Eta := [ K!1, K!1, K!1, K!1 ];  // placeholder: eta is recomputed from omega
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;
