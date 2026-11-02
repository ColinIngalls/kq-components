// NookG: Nookala Theorem A family, x3x2 = q23 x2x3 + (t*x4^2 + u*x1*x4 + s*x1^2), others q-commute
B := Rationals();
F0 := B;
F1<a> := FunctionField(F0);
F2<b> := FunctionField(F1);
F3<c> := FunctionField(F2);
F4<t> := FunctionField(F3);
F5<u> := FunctionField(F4);
F6<s> := FunctionField(F5);
K := F6;
FA<x1,x2,x3,x4> := FreeAlgebra(K, 4);
Rels := [
  x2*x1 - (a)*x1*x2,
  x3*x1 - (1/a)*x1*x3,
  x4*x1 - (1)*x1*x4,
  x3*x2 - (b)*x2*x3 - (t*x4^2 + u*x1*x4 + s*x1^2),
  x4*x2 - (c)*x2*x4,
  x4*x3 - (1/c)*x3*x4
];
Eta := [ K!1, K!1, K!1, K!1 ];
Twisted := false;
Alg := <K, FA, Rels, [x1,x2,x3,x4]>;
