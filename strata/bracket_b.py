#!/usr/bin/env python3
"""Task 2(b): proposed bracket [y^g A, y^d B] = y^{g+d}(i_d A ^ B + i_g B ^ A), i_d(E_i^E_j) = d_i E_j - d_j E_i,
projected onto HH^3 at Q (keep y^{g+d} E_K iff g+d in (N u {-1})^4, g+d+e_K >= 0 and g+d satisfies the C_Q
commutation condition at Q).  Unit term (pair (i,j), x_k x_l) <-> y^g E_i^E_j.  Compare, for every branch and every
pair of live weights, the dimension of the span of the projected brackets of unit terms with the exact rank (PB)."""
import json, glob, itertools, io, contextlib
from fractions import Fraction
from collections import Counter
with contextlib.redirect_stdout(io.StringIO()):
    import strata as S
G = S.G; GI = {g: i+1 for i, g in enumerate(G)}
B = json.load(open('branches.json'))
PB = {}
for f in glob.glob('logs/t1_*.log'):
    for l in open(f):
        if l.startswith('PB '):
            _, bi, a, c, r = l.split(); PB[(int(bi), int(a), int(c))] = int(r)
TRIS = list(itertools.combinations(range(4), 3))
def wedge3(u, v):
    """u: 1-vector dict {i: c}, v: 2-vector dict {(i,j): c} (i<j) -> 3-vector dict {K: c}"""
    out = {}
    for i, a in u.items():
        for (j, k), b in v.items():
            if i in (j, k): continue
            idx = sorted([i, j, k]); perm = [i, j, k]
            # sign of the permutation sorting perm
            sgn = 1
            p = perm[:]
            for x in range(3):
                for y in range(2 - x):
                    if p[y] > p[y+1]: p[y], p[y+1] = p[y+1], p[y]; sgn = -sgn
            K = tuple(idx); out[K] = out.get(K, 0) + sgn * a * b
    return out
def iota(d, ij):
    i, j = ij; out = {}
    if d[i]: out[j] = out.get(j, 0) + d[i]
    if d[j]: out[i] = out.get(i, 0) - d[j]
    return out
def bracket(g, A, d, Bp):
    t1 = wedge3(iota(d, A), {Bp: 1}); t2 = wedge3(iota(g, Bp), {A: 1})
    out = {}
    for t in (t1, t2):
        for K, c in t.items(): out[K] = out.get(K, 0) + c
    return {K: c for K, c in out.items() if c}
def unit_pairs(g):
    """the pairs (i,j) (0-based) of the unit terms of weight g"""
    out = []
    for (i, j) in S.PAIRS:
        for k, l in itertools.combinations_with_replacement(range(4), 2):
            h = [0]*4; h[k] += 1; h[l] += 1; h[i] -= 1; h[j] -= 1
            if tuple(h) == g: out.append((i, j))
    return out
def live_at(gp, comp):
    if min(gp) < -1: return False
    zero = tuple([0]*len(comp[2][0]))
    return all(S.char_on(c, comp) == (0, zero) for c in S.chars(gp))
def rank(vecs):
    M = [[Fraction(v.get(K, 0)) for K in TRIS] for v in vecs]
    r = 0; cols = len(TRIS)
    for c in range(cols):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]; M[i] = [x - f*y for x, y in zip(M[i], M[r])]
        r += 1
    return r
cmp = Counter(); bad = []
for bi, b in enumerate(B, 1):
    comp = (b['N'], b['rho'], b['E'] if b['dim'] > 0 else [[] for _ in range(6)])
    live = [tuple(g) for g in b['live'] if any(g)]
    for a, c in itertools.combinations_with_replacement(range(len(live)), 2):
        g, d = live[a], live[c]
        gd = tuple(x + y for x, y in zip(g, d))
        ug, ud = unit_pairs(g), unit_pairs(d)
        vecs = []
        for i, A in enumerate(ug):
            for j, Bp in enumerate(ud):
                if g == d and j < i: continue
                br = bracket(g, A, d, Bp)
                # keep only terms y^{g+d} E_K that exist (g+d+e_K >= 0)
                br = {K: v for K, v in br.items() if all(gd[l] + (1 if l in K else 0) >= 0 for l in range(4))}
                vecs.append(br)
        rf = rank(vecs) if live_at(gd, comp) else 0
        x, y = sorted([GI[g], GI[d]])
        re = PB[(bi, x, y)]
        key = ('agree' if rf == re else 'DISAGREE', 'obstr' if re else 'unobstr')
        cmp[key] += 1
        if rf != re and len(bad) < 15: bad.append((bi, b['codim'], b['N'], g, d, gd, live_at(gd, comp), rf, re))
print("Task 2(b) vs exact (all branches, all pairs of live nonzero weights incl. g = d):")
for k, v in sorted(cmp.items()): print(" ", k, v)
for x in bad: print("  disagree: branch %d codim %d N %d  g %s d %s g+d %s live %s  formula rank %d exact %d" % x)

# ---- joint spans per target weight w (all pairs of live weights landing in w), exact (PW) vs formula
PW = {}
for f in glob.glob('logs/t1w_*.log'):
    for l in open(f):
        if l.startswith('PW '):
            parts = l.split(); bi = int(parts[1]); w = tuple(int(x) for x in ' '.join(parts[2:-1]).strip('[] ').split(','))
            PW[(bi, w)] = int(parts[-1])
cmpw = Counter(); badw = []
for bi, b in enumerate(B, 1):
    comp = (b['N'], b['rho'], b['E'] if b['dim'] > 0 else [[] for _ in range(6)])
    live = [tuple(g) for g in b['live'] if any(g)]
    byw = {}
    for a, c in itertools.combinations_with_replacement(range(len(live)), 2):
        g, d = live[a], live[c]; gd = tuple(x + y for x, y in zip(g, d))
        for i, A in enumerate(unit_pairs(g)):
            for j, Bp in enumerate(unit_pairs(d)):
                if g == d and j < i: continue
                br = bracket(g, A, d, Bp)
                br = {K: v for K, v in br.items() if all(gd[l] + (1 if l in K else 0) >= 0 for l in range(4))}
                byw.setdefault(gd, []).append(br)
    for w, vecs in byw.items():
        rf = rank(vecs) if live_at(w, comp) else 0
        re = PW.get((bi, w), 0)
        cmpw['agree' if rf == re else 'DISAGREE'] += 1
        if rf != re and len(badw) < 10: badw.append((bi, w, rf, re))
print("joint spans per (branch, target weight):", dict(cmpw), badw)
