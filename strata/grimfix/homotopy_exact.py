"""EXACT check of the corrected Lemma 3.7 over Z[q_ij^{+-1}]: d(phi) + phi(d) = mu(x)1 - 1(x)mu on all basis elements
eps_beta (x) x^alpha eps_gamma of total degree <= D (n variables).  Coefficients are Laurent polynomials (dicts)."""
import itertools, sys
n = int(sys.argv[1]); D = int(sys.argv[2]); VARIANT = sys.argv[3] if len(sys.argv) > 3 else 'corrected'
PAIRS = [(i, j) for i in range(n) for j in range(i+1, n)]; PI = {p: k for k, p in enumerate(PAIRS)}; NP = len(PAIRS)
ONE = {(0,)*NP: 1}
def lp_add(a, b, s=1):
    c = dict(a)
    for k, v in b.items():
        c[k] = c.get(k, 0) + s*v
        if c[k] == 0: del c[k]
    return c
def lp_mul(a, b):
    c = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(x+y for x, y in zip(k1, k2)); c[k] = c.get(k, 0) + v1*v2
            if c[k] == 0: del c[k]
    return c
def qpow(i, j, e, minus=False):
    """(q_ij)^e or (-q_ij)^e as a Laurent monomial; q_ii = -1, q_ji = q_ij^-1"""
    if i == j: base_sign, ex = -1, [0]*NP
    else:
        ex = [0]*NP; base_sign = 1
        if i < j: ex[PI[(i, j)]] = 1
        else: ex[PI[(j, i)]] = -1
    s = base_sign * (-1 if minus else 1)
    return {tuple(x*e for x in ex): (s ** (e % 2)) if e >= 0 else (s ** ((-e) % 2))}
def mono_mul(a, b):
    if any(a[i] and b[i] for i in range(n)): return None
    c = ONE
    for k in range(n):
        if not b[k]: continue
        for l in range(k+1, n):
            if a[l]: c = lp_mul(c, qpow(l, k, 1, minus=True))
    return c, tuple(a[i] + b[i] for i in range(n))
def e_(j): return tuple(1 if i == j else 0 for i in range(n))
Z = (0,)*n
def add(Dct, k, v):
    if k in Dct:
        Dct[k] = lp_add(Dct[k], v)
        if not Dct[k]: del Dct[k]
    elif v: Dct[k] = dict(v)
def dK_eps(beta):
    m = sum(beta); out = {}
    for j in range(n):
        if beta[j] == 0: continue
        bj = tuple(beta[i] - (1 if i == j else 0) for i in range(n))
        c1 = ONE
        for l in range(j): c1 = lp_mul(c1, qpow(l, j, beta[l]))
        c2 = {k: v * (-1) ** m for k, v in ONE.items()}
        for l in range(j+1, n): c2 = lp_mul(c2, qpow(j, l, beta[l]))
        add(out, (e_(j), bj, Z), c1); add(out, (Z, bj, e_(j)), c2)
    return out
def lmul(a, elt):
    out = {}
    for (x, be, y), c in elt.items():
        r = mono_mul(a, x)
        if r: add(out, (r[1], be, y), lp_mul(c, r[0]))
    return out
def rmul(elt, b):
    out = {}
    for (x, be, y), c in elt.items():
        r = mono_mul(y, b)
        if r: add(out, (x, be, r[1]), lp_mul(c, r[0]))
    return out
def dK(elt):
    out = {}
    for (a, be, b), c in elt.items():
        for k, v in rmul(lmul(a, dK_eps(be)), b).items(): add(out, k, lp_mul(c, v))
    return out
def dKK(elt):
    out = {}
    for (a, be, b, ga, c), co in elt.items():
        for (a2, be2, b2), v in dK({(a, be, b): ONE}).items(): add(out, (a2, be2, b2, ga, c), lp_mul(co, v))
        s = (-1) ** sum(be)
        for (b2, ga2, c2), v in dK({(b, ga, c): ONE}).items(): add(out, (a, be, b2, ga2, c2), {k: s*x for k, x in lp_mul(co, v).items()})
    return out
def F(elt):
    out = {}
    for (a, be, b, ga, c), co in elt.items():
        if sum(be) == 0:
            r = mono_mul(a, b)
            if r: add(out, (r[1], ga, c), lp_mul(co, r[0]))
        if sum(ga) == 0:
            r = mono_mul(b, c)
            if r: add(out, (a, be, r[1]), {k: -x for k, x in lp_mul(co, r[0]).items()})
    return out
def phi_basic(beta, alpha, gamma):
    out = {}
    for l in range(n):
        if alpha[l] != 1: continue
        if any(beta[k] for k in range(l+1, n)) or any(gamma[k] for k in range(l)): continue
        c = {k: v * (-1) ** sum(beta) for k, v in ONE.items()}
        if VARIANT == 'corrected':
            for k in range(l+1, n): c = lp_mul(c, qpow(l, k, alpha[k] * (beta[l] + 1), minus=True))
            for k in range(l):      c = lp_mul(c, qpow(k, l, alpha[k] * (gamma[l] + 1), minus=True))
            for r in range(l):
                for s in range(l+1, n): c = lp_mul(c, qpow(r, s, alpha[r]*alpha[s] + alpha[s]*beta[r] + alpha[r]*gamma[s], minus=True))
        else:   # 'printed', 'literal': as in Lemma 3.7.  Second product: its statement reads 1 < k <= l ('literal'); the
                # induction step of her proof reads 1 <= k < l ('printed').  (The k = l factor is 1, since -q_ll = 1.)
            for k in range(l+1, n): c = lp_mul(c, qpow(l, k, alpha[k] * (gamma[l] + 1), minus=True))
            for k in (range(1, l+1) if VARIANT == 'literal' else range(l)):
                c = lp_mul(c, qpow(k, l, alpha[k] * (beta[l] + 1), minus=True))
            for r in range(n):
                for s in range(r+1, n):
                    if l in (r, s): continue
                    c = lp_mul(c, qpow(r, s, alpha[r]*(alpha[s]+gamma[s]) + alpha[s]*beta[r], minus=True))
        left = tuple(alpha[k] if k > l else 0 for k in range(n)); right = tuple(alpha[k] if k < l else 0 for k in range(n))
        nb = tuple(beta[k] + gamma[k] + (1 if k == l else 0) for k in range(n))
        add(out, (left, nb, right), c)
    return out
def phi(elt):
    out = {}
    for (a, be, b, ga, c), co in elt.items():
        for k, v in rmul(lmul(a, phi_basic(be, b, ga)), c).items(): add(out, k, lp_mul(co, v))
    return out
for be in [v for v in itertools.product(range(3), repeat=n) if 1 < sum(v) <= 3]:
    assert not dK(dK({(Z, be, Z): ONE})), be
vecs = [v for v in itertools.product(range(D+1), repeat=n) if sum(v) <= D]
tot = bad = 0; first = None
for be in vecs:
    for ga in vecs:
        if sum(be) + sum(ga) > D: continue
        for al in itertools.product([0, 1], repeat=n):
            z = {(Z, be, al, ga, Z): ONE}
            lhs = dK(phi(z))
            for k, v in phi(dKK(z)).items(): add(lhs, k, v)
            for k, v in F(z).items(): add(lhs, k, {kk: -x for kk, x in v.items()})
            tot += 1
            if lhs:
                bad += 1
                if first is None: first = (be, al, ga, lhs)
print("EXACT Lemma 3.7 (%s), n=%d, total degree <= %d: %d basis elements, %d fail" % (VARIANT, n, D, tot, bad))
if first: print("  first failure:", first)
