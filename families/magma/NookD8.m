// NookD8: D8 (b0028 triple, q12 = -1) over Q(s), at the branch point u = (5,7), RELS c_13 = c_15 = 1 (torus normalisation; t2 = t3 = -1 in x4x3 = q34 x3x4 + t2 x2^2 + t3 x1^2);
// exact component of the fixed-coordinate Kuranishi fibre (families/d8_family.m2, 2026-11-02); RELS coordinate c_3 = -14 s/5, i.e. t1 = 14 s/5 in x2x1 = -x1x2 + t1 x3x4.
B := Rationals();
F0 := B;
F1<s> := FunctionField(F0);
K := F1;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  (1)*x1*x2 + (1)*x2*x1 + ((-14*s)/5)*x3*x4,
  (125/(7*s^2-175))*x1*x3 + (s/(s^2-25))*x2*x3 + (1)*x3*x1,
  ((-7)/5)*x1*x4 + (7*s/25)*x2*x4 + (1)*x4*x1,
  (25*s/(7*s^2-175))*x1*x3 + (5/(s^2-25))*x2*x3 + (1)*x3*x2,
  (s)*x1*x4 + (-5)*x2*x4 + (1)*x4*x2,
  (1)*x1*x1 + (1)*x2*x2 + ((-7*s^2-175)/25)*x3*x4 + (1)*x4*x3
];
Eta := [ K!1, K!1, K!1, K!1 ];  // placeholder: eta is recomputed from omega
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;
