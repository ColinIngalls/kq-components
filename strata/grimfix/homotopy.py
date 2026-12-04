"""Check Grimley Lemma 3.7: d(phi) + phi(d) = F_K = mu (x) 1 - 1 (x) mu on K (x)_Lambda K, Lambda = Lambda_q in n
variables (x_i x_j = -q_ij x_j x_i, x_i^2 = 0), at a random q mod p.  K: free bimodule on eps_beta, beta in N^n,
d(eps_beta) = sum_j ( prod_{l<j} q_lj^{beta_l} x_j eps_{beta-[j]} + (-1)^m prod_{l>j} q_jl^{beta_l} eps_{beta-[j]} x_j )."""
import itertools, random, sys
from collections import defaultdict
P = 1000003
n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
rng = random.Random(7)
Q = {}
for i in range(n):
    for j in range(i+1, n):
        Q[(i, j)] = rng.randrange(2, P-1); Q[(j, i)] = pow(Q[(i, j)], P-2, P)
for i in range(n): Q[(i, i)] = P - 1          # q_ii = -1
def q(i, j): return Q[(i, j)]
def mono_mul(a, b):
    """x^a x^b in Lambda_q (a, b in {0,1}^n tuples) -> (coef, c) or None"""
    if any(a[i] and b[i] for i in range(n)): return None
    c = 1
    # move each x_k of b (k increasing) left past x_l of a with l > k: x_l x_k = -q_lk x_k x_l
    for k in range(n):
        if not b[k]: continue
        for l in range(k+1, n):
            if a[l]: c = c * (P - q(l, k)) % P
    return c, tuple(a[i] + b[i] for i in range(n))
def e(j): return tuple(1 if i == j else 0 for i in range(n))
Z = tuple([0]*n)
def add(D, k, v):
    D[k] = (D.get(k, 0) + v) % P
    if D[k] == 0: del D[k]
# K element: {(a, beta, b): c} = x^a eps_beta x^b
def dK_eps(beta):
    m = sum(beta); out = {}
    for j in range(n):
        if beta[j] == 0: continue
        bj = tuple(beta[i] - (1 if i == j else 0) for i in range(n))
        c1 = 1
        for l in range(j): c1 = c1 * pow(q(l, j), beta[l], P) % P
        c2 = (-1) ** m
        for l in range(j+1, n): c2 = c2 * pow(q(j, l), beta[l], P) % P
        add(out, (e(j), bj, Z), c1); add(out, (Z, bj, e(j)), c2 % P)
    return out
def lmul(a, elt):
    out = {}
    for (x, be, y), c in elt.items():
        r = mono_mul(a, x)
        if r: add(out, (r[1], be, y), c * r[0])
    return out
def rmul(elt, b):
    out = {}
    for (x, be, y), c in elt.items():
        r = mono_mul(y, b)
        if r: add(out, (x, be, r[1]), c * r[0])
    return out
def dK(elt):
    out = {}
    for (a, be, b), c in elt.items():
        for k, v in rmul(lmul(a, dK_eps(be)), b).items(): add(out, k, c * v)
    return out
# K (x) K element: {(a, beta, b, gamma, c): coef} = x^a eps_beta (x) x^b eps_gamma x^c
def dKK(elt):
    out = {}
    for (a, be, b, ga, c), co in elt.items():
        # d(x^a eps_be x^b) (x) eps_ga x^c
        for (a2, be2, b2), v in dK({(a, be, b): 1}).items():
            add(out, (a2, be2, b2, ga, c), co * v)
        # (-1)^|be| x^a eps_be (x) d(x^b eps_ga x^c)
        s = (-1) ** sum(be)
        for (b2, ga2, c2), v in dK({(b, ga, c): 1}).items():
            add(out, (a, be, b2, ga2, c2), co * v * s)
    return out
def F(elt):
    out = {}
    for (a, be, b, ga, c), co in elt.items():
        if sum(be) == 0:
            r = mono_mul(a, b)
            if r: add(out, (r[1], ga, c), co * r[0])
        if sum(ga) == 0:
            r = mono_mul(b, c)
            if r: add(out, (a, be, r[1]), -co * r[0])
    return out
def mq(i, j): return (P - q(i, j)) % P
def phi_basic(beta, alpha, gamma):
    """Lemma 3.7: phi(eps_beta (x) x^alpha eps_gamma) as a K element"""
    out = {}
    for l in range(n):
        if alpha[l] != 1: continue
        if any(beta[k] for k in range(l+1, n)): continue
        if any(gamma[k] for k in range(l)): continue
        c = (-1) ** sum(beta) % P
        for k in range(l+1, n): c = c * pow(mq(l, k), alpha[k] * (gamma[l] + 1), P) % P
        for k in range(l): c = c * pow(mq(k, l), alpha[k] * (beta[l] + 1), P) % P
        for r in range(n):
            for s in range(r+1, n):
                if r == l or s == l: continue
                c = c * pow(mq(r, s), alpha[r] * (alpha[s] + gamma[s]) + alpha[s] * beta[r], P) % P
        left = tuple(alpha[k] if k > l else 0 for k in range(n)); right = tuple(alpha[k] if k < l else 0 for k in range(n))
        nb = tuple(beta[k] + gamma[k] + (1 if k == l else 0) for k in range(n))
        add(out, (left, nb, right), c)
    return out
def phi(elt, basic=phi_basic):
    out = {}
    for (a, be, b, ga, c), co in elt.items():
        for k, v in rmul(lmul(a, basic(be, b, ga)), c).items(): add(out, k, co * v)
    return out
def check(basic=phi_basic, maxdeg=3, verbose=6):
    bad = 0; tot = 0; ex = []
    vecs = [v for v in itertools.product(range(maxdeg+1), repeat=n) if sum(v) <= maxdeg]
    for be in vecs:
        for ga in vecs:
            if sum(be) + sum(ga) > maxdeg: continue
            for al in itertools.product([0, 1], repeat=n):
                z = {(Z, be, al, ga, Z): 1}
                lhs = dK(phi(z, basic)); 
                for k, v in phi(dKK(z), basic).items(): add(lhs, k, v)
                rhs = F(z)
                diff = dict(lhs)
                for k, v in rhs.items(): add(diff, k, -v)
                tot += 1
                if diff:
                    bad += 1
                    if len(ex) < verbose: ex.append((be, al, ga, len(diff)))
    return tot, bad, ex
if __name__ == '__main__':
    # sanity: d^2 = 0
    for be in [v for v in itertools.product(range(3), repeat=n) if 1 < sum(v) <= 3]:
        assert not dK(dK({(Z, be, Z): 1})), be
    print("n =", n, ": d^2 = 0 OK")
    tot, bad, ex = check()
    print("Lemma 3.7 homotopy check: %d basis elements, %d fail" % (tot, bad)); print(*ex, sep='\n')
