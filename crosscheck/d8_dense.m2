-- d8_dense.m2 (2026-11-02): is D8 dense in the classification component st114_222_6?
-- Chart: superpotential coefficients on StWords (cyclic representatives), eta = (ss1, 1/ss1, 1, 1); D8 maps in with
-- pi = [3,4,1,2] (KMATCH, memb_NookD8full__114.log).  At a rational D8 point: rank of (d/du, d/ds, gl2 x t2 tangents) on the
-- 19 coordinates vs the tangent dimension of st114_222_6 (Jacobian of its ideal) at that point.
load "../certificates/ks_lib.m2";
RS = QQ[ss1, cc_1..cc_19];
load "st114_222_6_ideal.m2";
pr = x -> (stderr << x << endl);
-- D8 family as in ks_D78.m2
U8 = frac(QQ[a1, a2, s]);
c16 = -(a2/a1^2)*s^2; c10 = c16/(c16 + a2); c9 = -a1*s/(c16 + a2);
cv = {0, 0, -2*a2*s/a1, 0, a2^2*c9/a1^3, a1*c10, a2*s/a1, 0, c9, c10, s, 0, 1, 0, 1, c16};
c = k -> cv#(k-1);
RELS8 = {{c 1,(1+c 4),0,0,1,c 2,0,0,0,0,0,c 3,0,0,0,0}, {0,0,(-a1+c 6),0,0,0,c 5,0,a2,0,0,0,0,0,0,0},
  {0,0,0,(-a2+c 8),0,0,0,c 7,0,0,0,0,a1,0,0,0}, {0,0,c 9,0,0,0,(-1+c 10),0,0,a1,0,0,0,0,0,0},
  {0,0,0,c 11,0,0,0,(-a1+c 12),0,0,0,0,0,1,0,0}, {c 13,c 14,0,0,0,c 15,0,0,0,0,0,(-a2+c 16),0,0,1,0}};
R8 = matrix apply(RELS8, r -> apply(r, x -> x_U8));
-- superpotential: omega in R(x)V(x)V cap V(x)R(x)V cap V(x)V(x)R, via the projector Pi onto the annihilator of R
proj = R -> (G := inverse(R * transpose R); id_(QQ^16) - transpose R * G * R);
projDer = (R, D) -> (G := inverse(R * transpose R); dG := -G * (D * transpose R + R * transpose D) * G;
    -(transpose D * G * R + transpose R * dG * R + transpose R * G * D));
I4 = id_(QQ^4);
Emat = P -> (P ** I4 ** I4) || (I4 ** P ** I4) || (I4 ** I4 ** P);     -- word index 64a+16b+4c+d (0-based), matches **
for pt in {{5, 7, 3/2}, {-3/2, 11/4, 2/3}} do (
    E := evalFamily(R8, pt); R := E#0; dRs := E#1;      -- dRs: d/da1, d/da2, d/ds
    P := proj R; E0 := Emat P;
    K := gens ker E0; if numcols K != 1 then error("dim omega = " | toString numcols K);
    om := K_{0};
    -- derivatives in u, v, s (eta varies with v and s: ss1 is a coordinate of the total space)
    dom := apply({0, 1, 2}, i -> (E1 := Emat projDer(R, dRs#i); solve(E0, -E1 * om)));
    -- gl(V)-tangents on omega: x_a -> x_a + e x_b in every slot; keep the ones preserving eta: diagonal, and a,b in {3,4}
    -- after the permutation pi = [3,4,1,2] (i.e. letters {1,2} of our D8)
    wi := (a, b, cc, d) -> 64*a + 16*b + 4*cc + d;
    act := (v, a, b) -> (out := mutableMatrix(QQ, 256, 1);
        for ix from 0 to 255 do (x := v_(ix, 0); if x != 0 then (w := {ix // 64, (ix // 16) % 4, (ix // 4) % 4, ix % 4};
            for k from 0 to 3 do if w#k == a then (w2 := replace(k, b, w); j := wi toSequence w2; out_(j, 0) = out_(j, 0) + x)));
        matrix out);
    grp := apply({(0,0), (1,1), (2,2), (3,3), (0,1), (1,0)}, ab -> act(om, ab#0, ab#1));
    -- chart coordinates: cc_j = omega_pi at StWords_j = omega at pi^-1(StWords_j); pi = [3,4,1,2] is an involution
    piInv := {2, 3, 0, 1};
    SW := {{4,4,4,4},{3,3,3,3},{3,4,3,4},{3,4,4,4},{3,3,4,4},{3,3,3,4},{1,2,1,2},{1,2,4,4},{1,4,2,4},{1,4,4,2},{1,2,3,4},{1,2,4,3},
        {1,3,2,4},{1,3,4,2},{1,4,2,3},{1,4,3,2},{1,2,3,3},{1,3,2,3},{1,3,3,2}};
    idxs := apply(SW, w -> wi toSequence apply(w, l -> piInv#(l - 1)));
    coords := v -> apply(idxs, j -> v_(j, 0));
    cp := coords om;
    -- ss1 = eta of our x3 (= eta_pi(1)): omega[rot w] = omega[w] * eta[w_4], rot w = (w4, w1, w2, w3)
    wsel := select(256, ix -> ix % 4 == 2 and om_(ix, 0) != 0 and om_(64*(ix % 4) + ix // 4, 0) != 0);
    w0 := first wsel; rw0 := 64*(w0 % 4) + w0 // 4;
    ss1f := v -> v_(rw0, 0) / v_(w0, 0);
    ss1 := ss1f om;
    dss1 := v' -> (v'_(rw0, 0) * om_(w0, 0) - om_(rw0, 0) * v'_(w0, 0)) / om_(w0, 0)^2;
    Rc := QQ[y_0..y_19];
    toRc := map(Rc, RS, gens Rc);
    gensQ := apply(st114gens, g -> toRc g);
    pt20 := matrix{{ss1} | cp};
    vanish := all(gensQ, g -> sub(g, pt20) == 0);
    J := matrix apply(gensQ, g -> apply(20, k -> sub(diff(Rc_k, g), pt20)));
    tdim := 20 - rank J;
    img := rank matrix(apply(dom, d -> {dss1 d} | coords d) | apply(grp, g -> {0} | coords g));
    pr("D8 point " | toString pt | ": omega on st114_222_6: " | toString vanish | "; ss1 = " | toString ss1 | "; tangent dim of st114_222_6 (total space incl. ss1) = " |
       toString tdim | "; rank of D8 (u,v,s) + gl2 x t2 image = " | toString img | (if img == tdim then "  => D8 DENSE in st114_222_6" else "")));
