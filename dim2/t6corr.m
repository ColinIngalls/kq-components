// Exact corrected family for the T6-type classes b0025/b0026: K_Q + t e_g + s e_d + C(t s) e_w, w = g + d, Q generic on the
// branch.  Second-order correction C solved over Q(u) on the unit terms of w (plus ambiguities), then exact flatness
// (rank S3 = 44) of the corrected family over Q(u)(t, s).
SetColumns(0);
load "../strata/kq_lib.m"; load "../strata/branches_data.m"; load "d2_data.m";
for CI in [2, 3] do
cl := CL[CI]; br := cl[1]; rho := cl[4]; E := cl[5]; S := cl[6];
F := FunctionField(Rationals(), 2);
q := [ F!((-1)^rho[r]) * &*[ F | F.i^E[r][i] : i in [1..2] ] : r in [1..6] ];
rr := KQRows(F, q);
S3, L3, Syz, SyzS3, Mc, H0 := Setup(F, rr);
g := S[1]; dl := S[2]; w := [ g[k] + dl[k] : k in [1..4] ];
tg := UnitTerms(g); td := UnitTerms(dl); tw := UnitTerms(w);
vA := TermVec(F, tg[1]); vB := TermVec(F, td[1]);
XA := Sigma1(F, S3, Syz, vA); XB := Sigma1(F, S3, Syz, vB);
beta := Flat(F, XA * BuildS3(F, toRows(vB)) + XB * BuildS3(F, toRows(vA)));
ns := Nrows(Syz); nr := Nrows(S3); ncl := Ncols(S3);
A0 := ZeroMatrix(F, #tw + ns*nr, ns*ncl);
for k in [1..#tw] do InsertBlock(~A0, Flat(F, Syz * BuildS3(F, toRows(TermVec(F, tw[k])))), k, 1); end for;
for s in [1..ns] do InsertBlock(~A0, S3, #tw + (s-1)*nr + 1, (s-1)*ncl + 1); end for;
ok, sol := IsConsistent(A0, -beta);
C := [ sol[1][k] : k in [1..#tw] ];
printf "b%o: g %o (term %o), d %o (term %o), w %o terms %o: solvable %o, C = %o\n", br, g, tg, dl, td, w, tw, ok, C;
Ft<t, s> := FunctionField(F, 2);
rows := KQRows(Ft, [ Ft!x : x in q ]);
rows[tg[1][1]][w2(tg[1][2], tg[1][3])] +:= t; rows[td[1][1]][w2(td[1][2], td[1][3])] +:= s;
for k in [1..#tw] do rows[tw[k][1]][w2(tw[k][2], tw[k][3])] +:= Ft!C[k] * t * s; end for;
printf "   exact flatness of the corrected family over Q(u)(t,s): rank S3 = %o (flat iff 44); naive rank %o\n", Rank(BuildS3(Ft, rows)),
    Rank(BuildS3(Ft, [ [ rows[i][j] - (exists{ k : k in [1..#tw] | tw[k][1] eq i and w2(tw[k][2], tw[k][3]) eq j } select (Ft!C[Index([ <x[1], w2(x[2], x[3])> : x in tw ], <i, j>)] * t * s) else 0) : j in [1..16] ] : i in [1..6] ]));
printf "   Q = %o\n", q;
end for;
quit;
