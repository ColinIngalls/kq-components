// Item J (handoff 2026-10-31): full quadratic obstruction on the 12 classes of HH2 (weights 0, e1-e4, e4-e1) at the
// generic point of B_J: q14 = 1, q24 = 1/q12, q34 = 1/q13, over Q(a, b, c) = Q(q12, q13, q23).
SetColumns(0);
load "../strata/kq_lib.m";
F<a,b,c> := FunctionField(Rationals(), 3);
q := [a, b, F!1, c, 1/a, 1/b];             // PAIRS 12 13 14 23 24 34
rr := KQRows(F, q);
S3, L3, Syz, SyzS3, Mc, H0 := Setup(F, rr);
NT := CobAnn(F, S3, Syz, SyzS3);
printf "rank S3 %o, cok dim %o\n", Rank(S3), Ncols(NT);
// delta q_r = s: row r = x_j x_i - q x_i x_j, so coefficient of x_i x_j moves by -s
dq := function(r, s) v := [ F!0 : j in [1..nU] ]; i := PAIRS[r][1]; j := PAIRS[r][2]; v[(r-1)*16 + w2(i, j)] := -s; return v; end function;
add := func< u, v | [ u[k] + v[k] : k in [1..nU] ] >;
term := func< r, k, l | TermVec(F, <r, k, l>) >;
names := ["H12","H13","H23", "hU","h2","h3", "eU","e2","e3", "fU","f2","f3"];
V := [ add(dq(1,1), dq(5,-1/a^2)), add(dq(2,1), dq(6,-1/b^2)), dq(4,1),          // H0: stratum directions
       dq(3,1), add(dq(1,1), dq(5,1/a^2)), add(dq(2,1), dq(6,1/b^2)),           // h (x) M: slots U, x2, x3
       term(3,1,1), term(5,1,2), term(6,1,3),                                      // e (x) M: (14) x1^2, (24) x1x2, (34) x1x3
       term(3,4,4), term(1,2,4), term(2,3,4) ];                                    // f (x) M: (14) x4^2, (12) x2x4, (13) x3x4
printf "tangent: %o\n", [ IsZero(Vector(F, v) * Mc) : v in V ];
H0m := Matrix(F, #H0, nU, &cat H0); r0 := Rank(H0m);
printf "rank(Hom(R,R)+B) %o; rank with the 12 classes %o (want +12)\n", r0, Rank(VerticalJoin(H0m, Matrix(F, 12, nU, &cat V)));
for g in [[0,0,0,0],[1,0,0,-1],[-1,0,0,1]] do Zg, rH, reps := WeightPart(F, Mc, H0, g); printf "HH2 weight %o: dim %o\n", g, #reps; end for;
X := [ Sigma1(F, S3, Syz, v) : v in V ]; SS := [ BuildS3(F, toRows(v)) : v in V ];
beta := func< i, j | Vector(F, Eltseq(Flat(F, X[i] * SS[j] + X[j] * SS[i]) * NT)) >;
B := [ [ beta(i, j) : j in [1..12] ] : i in [1..12] ];
printf "\nnonzero beta(i,j) (i <= j):\n";
for i in [1..12] do for j in [i..12] do if not IsZero(B[i][j]) then printf "  %o.%o ", names[i], names[j]; end if; end for; end for;
printf "\n1) beta = 0 on (H0 + h(x)M)^2: %o;  beta(H0, all) = 0: %o\n",
    forall{ <i,j> : i, j in [1..6] | IsZero(B[i][j]) }, forall{ <i,j> : i in [1..3], j in [1..12] | IsZero(B[i][j]) };
printf "3) beta = 0 on e x e: %o, on f x f: %o\n", forall{ <i,j> : i, j in [7..9] | IsZero(B[i][j]) }, forall{ <i,j> : i, j in [10..12] | IsZero(B[i][j]) };
// quadratic ob on A = sum A_i v_i (i = 4..12): ob = 1/2 sum_i A_i^2 beta(i,i) + sum_{i<j} A_i A_j beta(i,j)
P<hU,h2,h3,eU,e2,e3,fU,f2,f3> := PolynomialRing(F, 9);
Av := [ P.k : k in [1..9] ];
nc := Ncols(NT);
ob := [ &+[ (i eq j select 1/2 else 1) * Av[i-3] * Av[j-3] * B[i][j][k] : i in [4..12], j in [4..12] | i le j ] : k in [1..nc] ];
mons := MonomialsOfDegree(P, 2);
coef := func< f | [ MonomialCoefficient(f, m) : m in mons ] >;
OB := Matrix(F, nc, #mons, &cat [ coef(f) : f in ob ]);
printf "2) dim span of the quadratic components of ob on A: %o\n", Rank(OB);
// 3x3 matrix, rows (h, e, f), columns (U, 2, 3)
M := Matrix(P, 3, 3, [hU,(2/a)*h2,(2/b)*h3, eU,e2,e3, fU,f2,f3]);   // H_s = dlog(q14), dlog(q12 q24), dlog(q13 q34)
minors := Minors(M, 2);
MN := Matrix(F, #minors, #mons, &cat [ coef(f) : f in minors ]);
printf "   dim span of 2x2 minors of [A_U A_2 A_3] (rows H = dlog chars, e, f): %o; joint rank %o\n", Rank(MN), Rank(VerticalJoin(OB, MN));
// the ob components in a reduced basis
E := EchelonForm(OB);
printf "   echelon basis of ob span:\n";
for i in [1..Rank(OB)] do printf "     %o\n", &+[ E[i][k] * mons[k] : k in [1..#mons] ]; end for;
quit;
