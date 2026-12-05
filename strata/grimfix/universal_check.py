"""EXACT over Z[q^{+-1}], all weights including 0 (no strata involved).  For every pair of basis elements
x^a1 eps*_b1 (weight g), x^a2 eps*_b2 (weight d) of HH^2_0 and every basis element x^a3 eps*_b3 of K^3_w, w = g + d:
  (U1) all monomials of the corrected coefficient G agree modulo L = Z-span of the characters of g, d, w,
       so on the locus {g, d, w in C_Q} G = (sum of coefficients) q^e;
  (U2) sum of coefficients = -S, S = coefficient of y^w E_K in {y^g E_I, y^d E_J}   (so the zero patterns agree);
  (U3) r = e - f(a3,b3) + f(a1,b1) + f(a2,b2) has 2r in L, f(a,b)_kl = (b_k b_l - a_k a_l)/2  (so q^r = +-1 on the locus).
Also: (Q1) at q = 1 the bracket is exactly -{ , };  (G0) [E_I, E_J] = 0 identically."""
import sys, os, itertools
from fractions import Fraction as Fr
from collections import Counter
import exact_gauge0 as X0
X = X0.X; H = X.H
sys.argv = sys.argv[:1]
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import residual as RS
import universal as U
PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def f(a, b): return [Fr(b[k]*b[l] - a[k]*a[l], 2) for k, l in PAIRS]
st = Counter(); fails = []
for (g, i, d, j), o in X.T.items():
    w = tuple(x+y for x, y in zip(g, d))
    a1, b1 = H.basis(2, g)[i]; a2, b2 = H.basis(2, d)[j]
    s = U.SB.bracket(g, tuple(t for t in range(4) if a1[t]), d, tuple(t for t in range(4) if a2[t]))
    B3 = H.basis(3, w)
    for K in s:
        al = tuple(1 if t in K else 0 for t in range(4))
        if al not in [a for a, _ in B3]: st['S outside K^3 (killed by pi_Q)'] += 1
    for k in o:
        if k not in [a for a, _ in B3]: st['G outside K^3'] += 1
    # Q = 1
    for a3, b3 in B3:
        K = tuple(t for t in range(4) if a3[t]); G = o.get(a3, {}); sv = s.get(K, 0)
        st['Q1 ok' if sum(G.values()) == -sv else 'Q1 FAIL'] += 1
        if not any(g) and not any(d): st['G0 ok' if not G else 'G0 FAIL'] += 1
    if U.chars(w) is None: continue
    L = U.chars(g) + U.chars(d) + U.chars(w)
    for a3, b3 in B3:
        K = tuple(t for t in range(4) if a3[t]); G = o.get(a3, {}); sv = s.get(K, 0)
        terms = list(G.items())
        u1 = all(RS.in_zspan([e[k] - terms[0][0][k] for k in range(6)], L) for e, c in terms[1:]) if terms else True
        u2 = sum(c for e, c in terms) == -sv
        if terms and sv:
            F3, F1, F2 = f(a3, b3), f(a1, b1), f(a2, b2)
            r = [terms[0][0][k] - F3[k] + F1[k] + F2[k] for k in range(6)]
            u3 = all((2*x).denominator == 1 for x in r) and RS.in_zspan([int(2*x) for x in r], L)
            r_int = all(x.denominator == 1 for x in r) and RS.in_zspan([int(x) for x in r], L)
            st['U3 ok' if u3 else 'U3 FAIL'] += 1; st['r in L (eps = 1 on every locus component)' if r_int else 'r in L/2 only'] += 1
        st['U1 ok' if u1 else 'U1 FAIL'] += 1; st['U2 ok' if u2 else 'U2 FAIL'] += 1
        if not (u1 and u2) and len(fails) < 5: fails.append((g, a1, d, a2, K, terms, sv))
print("UNIVERSAL (all weights incl. 0, all K^3 outputs):", dict(st))
for x in fails: print("  fail:", x)
