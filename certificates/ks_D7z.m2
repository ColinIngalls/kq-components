-- ks_D7z.m2: KS certificate for D7 on the zeta-twisted coset (q12, q23 times zeta, zeta^3 = 1), over Q(zeta_3)
load "ks_lib.m2";
pr = x -> (stderr << x << endl);
PAIRS = {{1,2},{1,3},{1,4},{2,3},{2,4},{3,4}};
KQrels = q -> apply(6, r -> {(1, PAIRS#r#1, PAIRS#r#0), (-q#r, PAIRS#r#0, PAIRS#r#1)});
Kz = toField(QQ[z]/(z^2 + z + 1));
U7 = frac(QQ[u, v, t1, t2, t3, z]);
zz = z; numParams = 5;   -- z is substituted by the root of z^2+z+1 in Kz
rl = KQrels {zz/u, v, 1/v, zz*u, u, v};
rl = replace(1, rl#1 | {(-t1, 4, 4)}, rl); rl = replace(2, rl#2 | {(-t2, 3, 3)}, rl); rl = replace(5, rl#5 | {(-t3, 1, 1)}, rl);
R7 = relMatrix(U7, rl);

pr ksCertF("D7z", R7, {3/2, 5/7, 2, -3, 7/5, Kz_0}, Kz);
pr ksCertF("D7z", R7, {-4/3, 9/2, 1/3, 5, -2, Kz_0}, Kz);
