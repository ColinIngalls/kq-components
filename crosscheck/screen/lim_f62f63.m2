-- limit relation spaces of F62/F63 at their rank-5 K_Q hit (z = -1, [[p1,p3,p5],[p2,p4,p6]] rank 1) along random lines
load "fams.m2";
setRandomSeed 1029;
for fi in {61, 62} do (
  f := FAMS#fi;
  S := QQ[z, k, s1, s2, s3, p_1..p_12, t]; F := frac S;
  M := matrix apply(f#2, r -> apply(r, c -> value(c) * 1_F));
  for trial from 1 to 3 do (
    a := random(-9,9); b := random(-9,9); c := random(-9,9); l := random(-9,9); while a*b*c*l == 0 do (a = random(-9,9); b = random(-9,9); c = random(-9,9); l = random(-9,9));
    pt := {a, a*l, b, b*l, c, c*l};
    R := QQ[t]; FR := frac R;
    subs := {z => -1, k => random(1,9), s1 => random(1,9), s2 => random(1,9), s3 => random(1,9)} |
            apply(6, i -> p_(i+1) => pt#i + random(-9,9)*t) | apply(toList(7..12), i -> p_i => random(1,9));
    phi := map(FR, F, apply(gens S, v -> (q := select(subs, x -> x#0 === v); if #q > 0 then (q#0#1)*1_FR else if v === t then FR_0 else 0_FR)));
    Mt := phi M;
    Mt = matrix apply(numRows Mt, i -> (row := flatten entries Mt^{i}; d := lcm apply(row, x -> denominator x); apply(row, x -> lift(numerator(x*d), R) // lift(denominator(x*d), R))));
    Kt := gens ker Mt;                        -- 16 x 10, saturated
    Rsat := gens ker transpose Kt;            -- saturated row space (columns)
    L := sub(transpose Rsat, {R_0 => 0});     -- limit at t = 0
    rk := rank L;
    sq := apply(4, a -> L_{5*a});
    kq := all(sq, v -> v == 0) and all(flatten apply(4, a -> apply(toList(a+1..3), b -> rank L_{4*a+b, 4*b+a} <= 1)), x -> x);
    qnz := all(flatten apply(4, a -> apply(toList(a+1..3), b -> L_{4*a+b} != 0 and L_{4*b+a} != 0)), x -> x);
    print(f#0 | " trial " | toString trial | ": limit rank " | toString rk | "  K_Q " | toString kq | "  allq_nonzero " | toString qnz);
    if trial == 1 then print toString entries L;
    ));
