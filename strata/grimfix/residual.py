"""With mu(x^alpha eps*_beta) = prod_{k<l} q_kl^{(beta_k beta_l - alpha_k alpha_l)/2}: for every entry, the residual
r = e - f(out) + f(in1) + f(in2) (exponent of G / (c S mu3/(mu2 mu2')))  -- is 2r in the Z-span of the characters
L_{g,d,w}, is r itself in it, and what is c = (coefficient sum)/S?"""
import sys
from fractions import Fraction as Fr
from collections import Counter
sys.argv = sys.argv[:1]
import universal as U
H = U.H; PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def f(a, b): return [Fr(b[k]*b[l] - a[k]*a[l], 2) for k, l in PAIRS]
def in_zspan(v, L):
    """integer vector v in Z-span of integer rows L?  (Hermite via cyc.left_kernel trick: solve with unimodular reduction)"""
    import cyc
    if not any(v): return True
    if not L: return False
    # v in span_Z(L) iff the lattice spanned by L and v has the same determinant structure: check via HNF of L, then reduce v
    rows = [list(x) for x in L]
    # integer row echelon (HNF-like)
    m = len(rows); r = 0; piv = []
    for c in range(6):
        while True:
            nz = [i for i in range(r, m) if rows[i][c]]
            if not nz: break
            p = min(nz, key=lambda i: abs(rows[i][c])); rows[r], rows[p] = rows[p], rows[r]; done = True
            for i in range(r+1, m):
                if rows[i][c]:
                    q = rows[i][c] // rows[r][c]; rows[i] = [x - q*y for x, y in zip(rows[i], rows[r])]
                    if rows[i][c]: done = False
            if done: piv.append((r, c)); r += 1; break
    v = list(v)
    for i, c in piv:
        if v[c] % rows[i][c]: return False
        q = v[c] // rows[i][c]; v = [x - q*y for x, y in zip(v, rows[i])]
    return not any(v)
st = Counter(); ex = {}
for (g, i, d, j), o in U.T.items():
    if (g, i) > (d, j): continue
    w = tuple(x+y for x, y in zip(g, d)); Lw = U.chars(w)
    if Lw is None: continue
    L = U.chars(g) + U.chars(d) + Lw
    a1, b1 = H.basis(2, g)[i]; a2, b2 = H.basis(2, d)[j]
    s = U.SB.bracket(g, tuple(t for t in range(4) if a1[t]), d, tuple(t for t in range(4) if a2[t]))
    for al3, be3 in H.basis(3, w):
        K = tuple(t for t in range(4) if al3[t]); G = o.get(al3, {}); sv = s.get(K, 0)
        if sv == 0: continue
        f3 = f(al3, be3); fa = f(a1, b1); fb = f(a2, b2)
        # every term separately: residual and coefficient
        for e, c in G.items():
            r = [e[k] - f3[k] + fa[k] + fb[k] for k in range(6)]
            r2 = [int(2*x) for x in r]
            integral = all(x.denominator == 1 for x in r)
            key = ('r integral' if integral else 'r half-integral', 'r in Z-span' if integral and in_zspan([int(x) for x in r], L) else
                   ('2r in Z-span' if in_zspan(r2, L) else '2r NOT in Z-span'))
            st[key] += 1; ex.setdefault(key, ((g, a1, d, a2, K), r, L))
        st[('ratio', Fr(sum(G.values()), sv))] += 1
for k, v in sorted(st.items(), key=str): print(k, v)
for k, v in ex.items(): print(k, v)
