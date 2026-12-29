#!/usr/bin/env python3
"""Exact stratification of T = G_m^6 (q12,q13,q14,q23,q24,q34; A-side x_j x_i = q_ij x_i x_j) by the live set of the
31 weights gamma = beta - alpha (handoff section 0).  gamma is live at Q iff chi_{gamma,l}(Q) = 1 for every l with
gamma_l >= 0, chi_{gamma,l} = prod_{k != l} q_kl^gamma_k (x_l x_k = q_kl x_k x_l, q_kl = 1/q_lk).
A BRANCH is an irreducible component H of ker(L_S) = {Q : chi(Q) = 1 for chi in L_S} (L_S = lattice of the characters
of the weights in S) whose generic live set is exactly S.  Components of ker(L): Smith form C = P^-1 D V^-1 ...
Pure integer arithmetic.  Output: branches.json (lattice, generic point, live set) + summary tables."""
import itertools, json, sys
from fractions import Fraction
from math import gcd
from functools import reduce

PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
PIDX = {p: i for i, p in enumerate(PAIRS)}

def weights():
    W = {}
    for a in PAIRS:
        for b in itertools.combinations_with_replacement(range(4), 2):
            g = [0]*4
            g[b[0]] += 1; g[b[1]] += 1; g[a[0]] -= 1; g[a[1]] -= 1
            W.setdefault(tuple(g), []).append((a, b))
    return W

def chars(g):
    """character exponent vectors (in Z^6) of the live conditions of weight g"""
    out = []
    for l in range(4):
        if g[l] < 0: continue
        v = [0]*6
        for k in range(4):
            if k == l or g[k] == 0: continue
            if k < l: v[PIDX[(k, l)]] += g[k]
            else:     v[PIDX[(l, k)]] -= g[k]
        if any(v): out.append(tuple(v))
    return out

# ---------- Smith normal form over Z: returns (D, U, V) with U*C*V = D (U, V unimodular) ----------
def smith(C):
    m, n = len(C), len(C[0]) if C else 6
    A = [row[:] for row in C]
    U = [[int(i == j) for j in range(m)] for i in range(m)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]
    def swapr(M, i, j): M[i], M[j] = M[j], M[i]
    def swapc(M, i, j):
        for r in M: r[i], r[j] = r[j], r[i]
    t = 0
    while t < min(m, n):
        nz = [(abs(A[i][j]), i, j) for i in range(t, m) for j in range(t, n) if A[i][j] != 0]
        if not nz: break
        _, i, j = min(nz)
        swapr(A, t, i); swapr(U, t, i); swapc(A, t, j); swapc(V, t, j)
        done = False
        while not done:
            done = True
            for i in range(t+1, m):
                q = A[i][t] // A[t][t]
                if q:
                    A[i] = [x - q*y for x, y in zip(A[i], A[t])]; U[i] = [x - q*y for x, y in zip(U[i], U[t])]
                if A[i][t] != 0:
                    swapr(A, t, i); swapr(U, t, i); done = False; break
            if not done: continue
            for j in range(t+1, n):
                q = A[t][j] // A[t][t]
                if q:
                    for r in A: r[j] -= q*r[t]
                    for r in V: r[j] -= q*r[t]
                if A[t][j] != 0:
                    swapc(A, t, j); swapc(V, t, j); done = False; break
            if not done: continue
            # divisibility condition
            for i in range(t+1, m):
                for j in range(t+1, n):
                    if A[i][j] % A[t][t] != 0:
                        A[t] = [x + y for x, y in zip(A[t], A[i])]; U[t] = [x + y for x, y in zip(U[t], U[i])]
                        done = False; break
                if not done: break
        if A[t][t] < 0:
            A[t] = [-x for x in A[t]]; U[t] = [-x for x in U[t]]
        t += 1
    return A, U, V

def components(L):
    """components of ker(L) in G_m^6.  log q = V log u; conditions d_i log u_i = 0 (i < r), u_i free (i >= r).
    A component = generic point q_j = prod_i u_i^{V[j][i]}, u_i = exp(2 pi i a_i/d_i) (i < r), u_i = t_{i-r} free.
    Returned as (N, root exponents rho_j in Z/N, t-exponent matrix E (6 x (6-r)))."""
    L = [list(v) for v in L if any(v)]
    if not L:
        return 6, [ (1, [0]*6, [[int(j == i) for i in range(6)] for j in range(6)]) ]
    D, U, V = smith(L)
    ds = [D[i][i] for i in range(min(len(D), 6)) if D[i][i] != 0]
    r = len(ds)
    N = reduce(lambda x, y: x*y//gcd(x, y), ds, 1)
    E = [[V[j][i] for i in range(r, 6)] for j in range(6)]
    comps = []
    for a in itertools.product(*[range(d) for d in ds]):
        rho = [sum(V[j][i] * a[i] * (N // ds[i]) for i in range(r)) % N for j in range(6)]
        comps.append((N, rho, E))
    return 6 - r, comps

def char_on(c, comp):
    """chi_c on the component: (root exponent mod N, t-exponent vector); trivial iff both zero"""
    N, rho, E = comp
    re = sum(c[j]*rho[j] for j in range(6)) % N
    te = tuple(sum(c[j]*E[j][i] for j in range(6)) for i in range(len(E[0])))
    return re, te

W = weights()
G = sorted(W)
CH = {g: chars(g) for g in G}

def live(comp):
    return frozenset(g for g in G if all(char_on(c, comp) == (0, tuple([0]*len(comp[2][0]))) for c in CH[g]))

def canon(comp, S):
    """canonical key of a component of ker(L_S): S + the values of chi on a canonical basis of sat(L_S)
    -> use the values (root exponent as a fraction) of all characters of the 31 weights' conditions and of the
    6 coordinate characters' t-free parts: simplest canonical invariant = the root values of chi on a Z-basis of
    sat(L) = characters vanishing in t.  We use the HNF-free invariant: the multiset is not enough, so key on the
    root-of-unity value of every chi_c with t-exponent 0, c ranging over a fixed finite generating set of sat(L)."""
    N, rho, E = comp
    # basis of sat(L) = {c : c.E = 0} : kernel of E^T over Z, from the Smith form of E^T
    ET = [[E[j][i] for j in range(6)] for i in range(len(E[0]))] if E[0] else []
    if ET and any(any(r) for r in ET):
        D, U, V = smith(ET)
        rk = sum(1 for i in range(min(len(D), 6)) if D[i][i] != 0)
        basis = [[V[j][i] for j in range(6)] for i in range(rk, 6)]
    else:
        basis = [[int(i == j) for i in range(6)] for j in range(6)]
    # reduce basis to HNF for canonicity (row-style, over Z)
    B = hnf(basis)
    vals = tuple(Fraction(sum(c[j]*rho[j] for j in range(6)) % N, N) for c in B)
    return (tuple(sorted(S)), tuple(map(tuple, B)), vals)

def hnf(rows):
    A = [r[:] for r in rows if any(r)]
    out = []; col = 0
    while A and col < 6:
        piv = [r for r in A if r[col] != 0]
        if not piv: col += 1; continue
        while len([r for r in A if r[col] != 0]) > 1:
            A.sort(key=lambda r: (r[col] == 0, abs(r[col])))
            p = A[0]
            A = [p] + [[x - (r[col] // p[col]) * y for x, y in zip(r, p)] if r[col] != 0 else r for r in A[1:]]
        A.sort(key=lambda r: (r[col] == 0, abs(r[col])))
        p = A.pop(0)
        if p[col] < 0: p = [-x for x in p]
        out.append(p); col += 1
        A = [r for r in A if any(r)]
    for i in range(len(out)):            # reduce above pivots
        c = next(j for j in range(6) if out[i][j] != 0)
        for k in range(i):
            q = out[k][c] // out[i][c]
            out[k] = [x - q*y for x, y in zip(out[k], out[i])]
    return out

def lat(S):
    return [c for g in S for c in CH[g]]

# BFS over branches
branches = {}
dim0, comps0 = components([])
start = comps0[0]
S0 = live(start)
queue = [(S0, start)]
branches[canon(start, S0)] = (S0, start, dim0)
while queue:
    S, comp = queue.pop()
    for g in G:
        if g in S: continue
        d, cs = components(lat(S | {g}))
        for c in cs:
            S2 = live(c)
            # c is a component of ker(L_{S u g}); it is also a component of ker(L_{S2}) (see docstring)
            k = canon(c, S2)
            if k not in branches:
                branches[k] = (S2, c, d); queue.append((S2, c))

def hh2(S):
    return sum(len(W[g]) for g in S)

# S4 action on weights and on branches
def perm_weight(g, p): h = [0]*4; [h.__setitem__(p[i], g[i]) for i in range(4)]; return tuple(h)
def perm_key(k, p):
    S = frozenset(perm_weight(g, p) for g in k[0])
    return S
orbits = {}
for k, (S, c, d) in branches.items():
    key = min(tuple(sorted(perm_weight(g, p) for g in S)) for p in itertools.permutations(range(4)))
    orbits.setdefault((key, d), []).append(k)

out = []
for k, (S, c, d) in branches.items():
    N, rho, E = c
    out.append({"live": sorted(S), "dim": d, "codim": 6 - d, "N": N, "rho": rho, "E": E,
                "hh2_formula": hh2(S), "ncomp_of_kerL": len(components(lat(S))[1])})
json.dump(out, open("branches.json", "w"))
print("weights:", len(G), " (pair,monomial) choices:", sum(len(v) for v in W.values()))
print("branches:", len(branches), " distinct live sets:", len({b['live'].__repr__() for b in out}))
from collections import Counter
print("branches by codim:", sorted(Counter(b['codim'] for b in out).items()))
print("nonidentity translates:", sum(any(b["rho"]) for b in out))
print("records with N > 1:", sum(b["N"] > 1 for b in out))
print("ker(L_S) reducible:", sum(b["ncomp_of_kerL"] > 1 for b in out))
# up to S4: classes of live sets
cls = {}
for b in out:
    S = [tuple(g) for g in b['live']]
    key = min(tuple(sorted(perm_weight(g, p) for g in S)) for p in itertools.permutations(range(4)))
    cls.setdefault((b['codim'], key), []).append(b)
print("live-set classes up to S4 by codim:", sorted(Counter(c for c, k in cls).items()))
tab = Counter((b[0][0], hh2([tuple(g) for g in b[1][0]['live']])) for b in [((c, k), v) for (c, k), v in cls.items()])
print("S4-classes: (codim, formula HH2_0 dim) -> count:")
for (c, h), n in sorted(tab.items()): print("  codim", c, "HH2", h, ":", n)
