"""Grimley Thm 3.9 (as implemented in ../grim.m, G = 1) with SYMBOLIC q: each coefficient is a Laurent polynomial in
q_ij (i<j), stored as {exponent tuple (6): int coefficient}.  q_ii = -1, q_ji = 1/q_ij, mq(i,j) = -qq(i,j)."""
import itertools
from collections import defaultdict
PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
PI = {p: k for k, p in enumerate(PAIRS)}
n = 4
def mono(sign, ex): return {tuple(ex): sign}
def qq(i, j):
    """returns (sign, exponent vector) of q_ij"""
    ex = [0]*6
    if i == j: return (-1, ex)
    if i < j: ex[PI[(i, j)]] = 1
    else: ex[PI[(j, i)]] = -1
    return (1, ex)
def mq(i, j):
    s, ex = qq(i, j); return (-s, ex)
def powmul(acc, f, e):
    """acc = [sign, ex]; multiply by f^e"""
    s, ex = f
    if e == 0: return
    acc[0] *= s ** (e % 2) if s == -1 else 1
    for k in range(6): acc[1][k] += ex[k] * e
def circ(gam, kap, alp, bet, factors=None):
    """(x^gam eps*_kap) o (x^alp eps*_bet): returns {(na, tot): {exponent tuple: coeff}}.
    factors: optional list of 8 booleans / ints scaling each of the 8 products' exponents (for variants)."""
    if factors is None: factors = [1]*8
    out = defaultdict(lambda: defaultdict(int))
    for r in range(n):
        if alp[r] != 1: continue
        tot = [kap[l] + bet[l] - (1 if l == r else 0) for l in range(n)]
        if any(t < 0 for t in tot): continue
        if any((l != r and tot[l] < bet[l]) for l in range(n)): continue
        for x in range(bet[r], tot[r] + 1):
            rp = [tot[l] if l < r else (bet[l] if l > r else x) for l in range(n)]
            rpp = [tot[l] - rp[l] for l in range(n)]
            d = [rp[l] - bet[l] for l in range(n)]
            sgn = (-1) ** ((sum(d)) * (sum(bet) + 1))
            acc = [sgn, [0]*6]
            for s in range(r): powmul(acc, mq(s, r), factors[0]*alp[s] * (rp[r] - bet[r] + 1))
            for k, l in itertools.product(range(n), repeat=2):
                if k < l < r: powmul(acc, qq(k, l), factors[1]*bet[k] * d[l])
            for k, l in itertools.product(range(n), repeat=2):
                if r < k < l: powmul(acc, qq(k, l), factors[2]*rpp[k] * bet[l])
            for s in range(r+1, n): powmul(acc, mq(r, s), factors[3]*alp[s] * (rpp[r] + 1))
            for t, u in itertools.product(range(n), repeat=2):
                if t < u and t != r and u != r:
                    powmul(acc, mq(t, u), factors[4]*(alp[t] * (alp[u] + rpp[u]) + alp[t] * (rp[u] - bet[u])))
            for s in range(r):
                for v in range(s+1, n): powmul(acc, mq(s, v), factors[5]*(-alp[s] * gam[v]))
            for v in range(r):
                for s in range(r+1, n): powmul(acc, mq(v, s), factors[6]*(-(gam[v] + alp[v]) * alp[s]))
            for s in range(r+1, n):
                for v in range(r, s): powmul(acc, mq(v, s), factors[7]*(-gam[v] * alp[s]))
            na = [alp[l] + gam[l] - (1 if l == r else 0) for l in range(n)]
            if any(v > 1 or v < 0 for v in na): continue
            out[(tuple(na), tuple(tot))][tuple(acc[1])] += acc[0]
    return out
def br(a1, b1, a2, b2, factors=None):
    o = defaultdict(lambda: defaultdict(int))
    for src in (circ(a1, b1, a2, b2, factors), circ(a2, b2, a1, b1, factors)):
        for k, p in src.items():
            for ex, c in p.items(): o[k][ex] += c
    return {k: {ex: c for ex, c in p.items() if c} for k, p in o.items() if any(p.values())}
def basis(deg, w):
    out = []
    for a in itertools.product([0, 1], repeat=4):
        if sum(a) != deg: continue
        b = tuple(a[i] + w[i] for i in range(4))
        if min(b) < 0: continue
        out.append((a, b))
    return out
