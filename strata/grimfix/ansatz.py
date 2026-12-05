"""Fit the universal exponent rescaling with a quadratic ansatz: for a basis element x^alpha eps*_beta of degree m
(m = 2: inputs, m = 3: outputs), the exponent of q_kl (k < l) is sum_t c^{(m)}_t phi_t(alpha, beta, k, l)."""
import pickle, itertools, sys
from fractions import Fraction as Fr
sys.argv = sys.argv[:1]
import universal as U
D = pickle.load(open('universal.pkl', 'rb')); nodes = D['nodes']
FUN = {
 'ak*al': lambda a, b, k, l: a[k]*a[l], 'ak*bl': lambda a, b, k, l: a[k]*b[l], 'bk*al': lambda a, b, k, l: b[k]*a[l],
 'bk*bl': lambda a, b, k, l: b[k]*b[l], 'ak': lambda a, b, k, l: a[k], 'al': lambda a, b, k, l: a[l],
 'bk': lambda a, b, k, l: b[k], 'bl': lambda a, b, k, l: b[l]}
names = list(FUN)
inv = {v: k for k, v in nodes.items()}
PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def ab(node):
    if node[0] == '2':
        _, g, i = node; return U.H.basis(2, g)[i]
    _, w, K = node; al = tuple(1 if t in K else 0 for t in range(4)); return al, tuple(al[t]+w[t] for t in range(4))
M = len(names); NC = 2*M
rows = []
for r in U.eqs:
    row = {}
    for key, v in r.items():
        if key == 10**9: row[NC] = row.get(NC, 0) + v; continue
        n, k6 = divmod(key, 6); node = inv[n]; a, b = ab(node); k, l = PAIRS[k6]; off = 0 if node[0] == '2' else M
        for t, nm in enumerate(names):
            x = FUN[nm](a, b, k, l)
            if x: row[off+t] = row.get(off+t, 0) + v*x
    rows.append({k: v for k, v in row.items() if v})
R, piv = U.rref(rows, NC)
if R is None: print("ansatz INCONSISTENT"); sys.exit()
print("ansatz consistent; pivots", len(piv), "of", NC)
sol = [Fr(0)]*NC
for c, i in piv.items(): sol[c] = R[i].get(NC, Fr(0))
print("HH2:", {names[t]: str(sol[t]) for t in range(M) if sol[t]}); print("HH3:", {names[t]: str(sol[M+t]) for t in range(M) if sol[M+t]})
free = [c for c in range(NC) if c not in piv]; print("free:", [('HH2' if c < M else 'HH3', names[c % M]) for c in free])
import itertools
for vals in itertools.product([-1, Fr(-1,2), 0, Fr(1,2), 1], repeat=len(free)):
    s = [Fr(0)]*NC
    for c, v in zip(free, vals): s[c] = v
    for c, i in piv.items(): s[c] = R[i].get(NC, Fr(0)) - sum(R[i].get(f, 0)*s[f] for f in free)
    if all(x.denominator == 1 for x in s):
        nz = sum(1 for x in s if x)
        print("INTEGRAL", nz, "HH2:", {names[t]: int(s[t]) for t in range(M) if s[t]}, "HH3:", {names[t]: int(s[M+t]) for t in range(M) if s[M+t]})
