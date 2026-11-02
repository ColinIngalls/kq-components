-- f86_qdim.m2: q-locus dimension of the F86 K_Q limit found by run_F86 (w = {0,1,0,3}, m = {0,2,0,-2,2,-2,-2,-2,0}).
-- Scale each parameter by 2 and by 3: if every q changes by 2^a and 3^a (same integer a), q is a monomial in the
-- parameters (up to constants) and the q-locus dimension = rank of the exponent matrix.
load "degen_F86_def.m2";
w = {0,1,0,3}; m = {0,2,0,-2,2,-2,-2,-2,0};
setRandomSeed 11;
for trial from 1 to 3 do (
  p0 = apply(9, i -> rndQ());
  q0 = limitQ(A, FAMRELS, 9, w, m, p0, null);
  if q0 === null then (pr "no K_Q limit at this p0"; continue);
  pr("p0 = " | toString p0 | ": q = " | toString q0);
  ex = apply(9, k -> (q2 := limitQ(A, FAMRELS, 9, w, m, replace(k, 2*p0#k, p0), null);
                       q3 := limitQ(A, FAMRELS, 9, w, m, replace(k, 3*p0#k, p0), null);
                       apply(6, j -> (r2 := q2#j / q0#j; r3 := q3#j / q0#j;
                           a := select(toList(-6..6), a -> r2 == 2^a and r3 == 3^a); if #a == 1 then a#0 else "X"))));
  pr("  exponent matrix (rows = parameters 1..9, columns = q12..q34): " | toString ex);
  if all(flatten ex, x -> x =!= "X") then pr("  q monomial in the parameters; q-locus dim = " | toString rank matrix ex));
