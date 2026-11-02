// NookD6p: Nookala dim-2 family (final handoff 11-01), relations x_j x_i = q_ij x_i x_j + extra
B := Rationals();
F0 := B;
F1<u> := FunctionField(F0);
F2<v> := FunctionField(F1);
F3<t> := FunctionField(F2);
F4<s> := FunctionField(F3);
K := F4;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x2*x1 - (v)*x1*x2 - (t*x4^2),
  x3*x1 - (u)*x1*x3,
  x4*x1 - (1/u)*x1*x4,
  x3*x2 - (1/(u*v^2))*x2*x3 - ((u^2*v+1)/(u*v^2*(u^2*v-1))*t*s*x1*x4),
  x4*x2 - (u)*x2*x4,
  x4*x3 - (v)*x3*x4 - (s*x1^2)
];
Eta := [ K!1, K!1, K!1, K!1 ];  // placeholder: eta is recomputed from omega
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;
