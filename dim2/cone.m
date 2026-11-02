// Order-2 obstruction cone at the generic point of a class's branch (Item J analogue, D2.3/D2.6).
// HH2 reps of all live weights (incl. 0) at the generic point (exact, over the branch function field); full beta
// mod B^3; quadric ideal ob(x) = sum_{i<=j} (i eq j ? 1/2 : 1) x_i x_j beta(i,j); then its minimal primes after
// specialising the branch parameters to a random rational point (cone decomposition: mod-p-free but at one point).
SetColumns(0);
load "../strata/kq_lib.m"; load "../strata/branches_data.m"; load "d2_data.m";
if Type(CI) eq MonStgElt then CI := StringToInteger(CI); end if;
SetSeed(7);
cl := CL[CI]; br := cl[1]; N := cl[2]; d := cl[3]; rho := cl[4]; E := cl[5]; S := cl[6];
K := N le 2 select Rationals() else CyclotomicField(N);
z := N le 2 select (N eq 1 select K!1 else K!-1) else K.1;
F := FunctionField(K, d);
q := [ F!(z^rho[r]) * &*[ F | F.i^E[r][i] : i in [1..d] ] : r in [1..6] ];
rr := KQRows(F, q);
S3, L3, Syz, SyzS3, Mc, H0 := Setup(F, rr);
NT := CobAnn(F, S3, Syz, SyzS3);
W := [[0,0,0,0]] cat S;
V := []; lab := [];
for g in W do _, _, reps := WeightPart(F, Mc, H0, g); V cat:= reps; lab cat:= [ <g, k> : k in [1..#reps] ]; end for;
n := #V;
printf "=== CONE b%o: HH2 classes %o: %o\n", br, n, [ <l[1], l[2]> : l in lab ];
X := [ Sigma1(F, S3, Syz, v) : v in V ]; SS := [ BuildS3(F, toRows(v)) : v in V ];
nc := Ncols(NT);
B := [ [ Vector(F, Eltseq(Flat(F, X[i] * SS[j] + X[j] * SS[i]) * NT)) : j in [1..n] ] : i in [1..n] ];
printf "nonzero beta pairs: %o\n", [ <i, j> : i, j in [1..n] | i le j and not IsZero(B[i][j]) ];
// specialise
repeat u0 := [ K!Random([2..40]) / Random([1..40]) : i in [1..d] ];
      ok := forall{ <i,j,k> : i, j in [1..n], k in [1..nc] | i gt j or Denominator(B[i][j][k]) eq 0 or Evaluate(Denominator(B[i][j][k]), u0) ne 0 };
until ok;
P := PolynomialRing(K, n);
ev := func< f | Evaluate(Numerator(f), u0) / Evaluate(Denominator(f), u0) >;
quads := [ &+[ P | (i eq j select 1/2 else 1) * ev(B[i][j][k]) * P.i * P.j : i, j in [1..n] | i le j and B[i][j][k] ne 0 ] : k in [1..nc] ];
I := ideal< P | [ f : f in quads | f ne 0 ] >;
printf "quadrics: span %o\n", #MinimalBasis(I);
mp := RadicalDecomposition(I);
printf "cone components: %o\n", #mp;
for Pp in mp do
    zeros := [ lab[i] : i in [1..n] | P.i in Pp ];
    printf "  COMP dim %o  vanishing classes %o\n     gens %o\n", Dimension(Pp), zeros, [ f : f in MinimalBasis(Pp) | not IsMonomial(f) ];
end for;
quit;
