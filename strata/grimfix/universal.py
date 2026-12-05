"""Search for a UNIVERSAL diagonal rescaling: exponent vectors f(node) in Q^6 such that for every entry of the corrected
bracket (inputs of weights g, d, output of weight w = g + d), on the locus {g, d, w in C_Q}:
    G = c * S * q^{f(out) - f(in1) - f(in2)}       (c a constant).
Exponent equations modulo L_{g,d,w} (the lattice spanned by the characters of g, d and w), over Q."""
import sys, os, itertools
from fractions import Fraction as Fr
sys.path.insert(0, '../grimfix'); HERE = os.getcwd(); os.chdir('../grimfix')
import harness as H, corrected as C, schouten as SB
os.chdir(HERE)
T = H.bracket_table(C.coef)
PI = H.PI
def chars(w):
    out = []
    if min(w) < -1: return None
    for l in range(4):
        if w[l] < 0: continue
        ex = [0]*6
        for k in range(4):
            if k == l or w[k] == 0: continue
            if k < l: ex[PI[(k, l)]] += w[k]
            else: ex[PI[(l, k)]] -= w[k]
        if any(ex): out.append(ex)
    return out
def rref(rows, ncols):
    """rows: list of dict col->Fr (last col index ncols = rhs). returns reduced rows, pivots"""
    piv = {}; R = []
    for r in rows:
        r = dict(r)
        for c in sorted(piv):
            if c in r and r[c]:
                f = r[c]; pr = R[piv[c]]
                for k, v in pr.items(): r[k] = r.get(k, 0) - f*v
                r = {k: v for k, v in r.items() if v}
        cols = [c for c in r if c < ncols]
        if not cols:
            if r.get(ncols, 0): return None, 'INCONSISTENT'
            continue
        c = min(cols); f = r[c]; r = {k: v/f for k, v in r.items()}
        for i, pr in enumerate(R):
            if c in pr:
                g = pr[c]; R[i] = {k: pr.get(k, 0) - g*r.get(k, 0) for k in set(pr) | set(r)}; R[i] = {k: v for k, v in R[i].items() if v}
        piv[c] = len(R); R.append(r)
    return R, piv
def annihilator(L):
    """rows spanning {a in Q^6 : a . l = 0 for l in L}"""
    R, piv = rref([{k: Fr(v) for k, v in enumerate(l) if v} for l in L], 6) if L else ([], {})
    free = [c for c in range(6) if c not in piv]; out = []
    for fcol in free:
        a = [Fr(0)]*6; a[fcol] = Fr(1)
        for c, i in piv.items(): a[c] = -R[i].get(fcol, Fr(0))
        out.append(a)
    return out
def entries(include_zero_weight=True):
    for (g, i, d, j), o in T.items():
        yield g, i, d, j, o
    if include_zero_weight:
        pass
nodes = {}; eqs = []; consts = []; multi_bad = 0
def nid(x):
    if x not in nodes: nodes[x] = len(nodes)
    return nodes[x]
for (g, i, d, j), o in T.items():
    if (g, i) > (d, j): continue
    w = tuple(x+y for x, y in zip(g, d)); Lg, Ld, Lw = chars(g), chars(d), chars(w)
    if Lw is None: continue
    L = Lg + Ld + Lw; ann = annihilator(L)
    a1, b1 = H.basis(2, g)[i]; a2, b2 = H.basis(2, d)[j]
    s = SB.bracket(g, tuple(t for t in range(4) if a1[t]), d, tuple(t for t in range(4) if a2[t]))
    for al3, be3 in H.basis(3, w):
        K = tuple(t for t in range(4) if al3[t]); G = o.get(al3, {}); sv = s.get(K, 0)
        terms = list(G.items())
        # multi-term: all exponents must agree mod L (check with ann)
        if len(terms) > 1:
            e0 = terms[0][0]
            for e, c in terms[1:]:
                if any(sum(a[k]*(e[k]-e0[k]) for k in range(6)) for a in ann): multi_bad += 1
        tot = sum(c for e, c in terms)
        if (tot == 0) != (sv == 0):
            consts.append(('ZP', g, i, d, j, K, terms, sv)); continue
        if sv == 0: continue
        e = terms[0][0]
        n3, n1, n2 = nid(('3', w, K)), nid(('2', g, i)), nid(('2', d, j))
        consts.append((n3, n1, n2, Fr(tot, sv), (g, i, d, j, K)))
        for a in ann:
            row = {}
            for k in range(6):
                if a[k]:
                    for nn, sg in ((n3, 1), (n1, -1), (n2, -1)):
                        key = nn*6 + k; row[key] = row.get(key, 0) + sg*a[k]
            row = {k: v for k, v in row.items() if v}
            rhs = sum(a[k]*e[k] for k in range(6))
            if rhs: row[10**9] = Fr(rhs)
            eqs.append(row)
print("nodes", len(nodes), "exponent equations", len(eqs), "multi-term entries not monomial mod L:", multi_bad,
      "zero-pattern mismatches:", sum(1 for c in consts if c[0] == 'ZP'))
NC = 6*len(nodes)
eqs2 = [{(k if k < 10**9 else NC): v for k, v in r.items()} for r in eqs]
R, piv = rref(eqs2, NC)
print("exponent system:", piv if R is None else "CONSISTENT, rank %d of %d unknowns" % (len(piv), NC))
import pickle; pickle.dump(dict(nodes=nodes, R=R, piv=piv, consts=consts, NC=NC), open('universal.pkl', 'wb'))
