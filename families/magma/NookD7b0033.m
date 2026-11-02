// NookD7b0033: D7 (triple, N = 3) on the z-twisted branch
B<z> := CyclotomicField(3);
F0 := B;
F1<u> := FunctionField(F0);
F2<v> := FunctionField(F1);
F3<t> := FunctionField(F2);
F4<s> := FunctionField(F3);
F5<r> := FunctionField(F4);
K := F5;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x2*x1 - (z^2/u)*x1*x2,
  x3*x1 - (v)*x1*x3 - (t*x4^2),
  x4*x1 - (1/v)*x1*x4 - (s*x3^2),
  x3*x2 - (z^2*u)*x2*x3,
  x4*x2 - (u)*x2*x4,
  x4*x3 - (v)*x3*x4 - (r*x1^2)
];
Eta := [ K!1, K!1, K!1, K!1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;
