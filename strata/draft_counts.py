#!/usr/bin/env python3
"""Reproduce the draft's Tables 2, 3, 5: distinct lattices L = sum of M_gamma over subsets (no saturation, no torsion
components), rank, S4-orbits, and HH2(L) = sum of #(alpha,beta) over gamma with M_gamma inside L."""
import itertools
from collections import Counter
import strata as S   # reuses weights / chars / hnf (runs the BFS on import; fine)
G, W, CH = S.G, S.W, S.CH
def key(rows): return tuple(map(tuple, S.hnf([list(r) for r in rows])))
def inlat(c, B):
    # c in Z-span of HNF basis B (rows, pivots increasing)
    v = list(c)
    for r in B:
        p = next(j for j in range(6) if r[j] != 0)
        if v[p] % r[p] != 0: return False
        q = v[p] // r[p]; v = [x - q*y for x, y in zip(v, r)]
    return not any(v)
lats = {}
base = [key(CH[g]) if CH[g] else () for g in G]
frontier = {k for k in set(base)}
lats = set(frontier)
while frontier:
    new = set()
    for L in frontier:
        for b in set(base):
            k = key(list(L) + list(b))
            if k not in lats: new.add(k)
    lats |= new; frontier = new
rk = Counter(len(L) for L in lats)
print("draft Table 2 (distinct lattices by rank):", [rk.get(r, 0) for r in range(7)])
def perm_char(c, p):
    v = [0]*6
    for (i, j), idx in S.PIDX.items():
        a, b = p[i], p[j]
        if a < b: v[S.PIDX[(a, b)]] += c[idx]
        else: v[S.PIDX[(b, a)]] -= c[idx]
    return v
orb = {}
for L in lats:
    k = min(key([perm_char(c, p) for c in L]) if L else () for p in itertools.permutations(range(4)))
    orb.setdefault(k, L)
rk2 = Counter(len(L) for L in orb)
print("draft Table 3 (S4-orbits by rank):", [rk2.get(r, 0) for r in range(7)])
def hh(L): return sum(len(W[g]) for g in G if all(inlat(c, L) for c in CH[g]))
t5 = Counter((len(L), hh(L)) for L in orb)
print("draft Table 5 (codim, HH2) -> count:", sorted(t5.items()))
