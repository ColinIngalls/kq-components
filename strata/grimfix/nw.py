"""Negron-Witherspoon bracket on HH^2_0 x HH^2_0 for Lambda_q (n = 4) with a CORRECT homotopy phi, solved per point
from d(phi) + phi(d) = mu(x)1 - 1(x)mu in total degrees 0, 1 (Grimley's ansatz: phi(eps_b (x) x^a eps_g) =
sum_{l: a_l = 1} u * x_{>l}^a eps_{b+g+[l]} x_{<l}^a).  Compared with the exact ranks / joint spans on all branches."""
import sys, itertools, random
from collections import defaultdict
sys.argv = ['x', '4']
SRC = open('homotopy.py').read().split("if __name__")[0]
exec(SRC)
import harness as H
P = H.P   # use the harness prime (p = 1 mod 1680) -- homotopy.py's arithmetic reads P globally
def set_q(qv):
    for (i, j), k in H.PI.items():
        Q[(i, j)] = qv[k] % P; Q[(j, i)] = pow(qv[k], P-2, P)
    for i in range(n): Q[(i, i)] = P - 1
def solve_phi(maxdeg=1):
    vecs = [v for v in itertools.product(range(2), repeat=n) if sum(v) <= maxdeg]
    UNK = {}; keys = []
    for be in vecs:
        for ga in vecs:
            if sum(be) + sum(ga) > maxdeg: continue
            for al in itertools.product([0, 1], repeat=n):
                for l in range(n):
                    if al[l]: UNK[(be, al, ga, l)] = len(keys); keys.append((be, al, ga, l))
    def phi_sym(elt):
        out = {}
        for (a, be, b, ga, c), co in elt.items():
            for l in range(n):
                if not b[l]: continue
                u = UNK[(be, b, ga, l)]
                left = tuple(b[k] if k > l else 0 for k in range(n)); right = tuple(b[k] if k < l else 0 for k in range(n))
                nb = tuple(be[k] + ga[k] + (1 if k == l else 0) for k in range(n))
                for kk, v in rmul(lmul(a, {(left, nb, right): 1}), c).items():
                    out.setdefault(kk, {}); out[kk][u] = (out[kk].get(u, 0) + co * v) % P
        return out
    rows = []
    for be in vecs:
        for ga in vecs:
            if sum(be) + sum(ga) > maxdeg: continue
            for al in itertools.product([0, 1], repeat=n):
                z = {(Z, be, al, ga, Z): 1}
                eq = {}
                for kk, lin in phi_sym(z).items():
                    for k2, v in dK({kk: 1}).items():
                        for u, c in lin.items():
                            eq.setdefault(k2, {}); eq[k2][u] = (eq[k2].get(u, 0) + v * c) % P
                for kk, lin in phi_sym(dKK(z)).items():
                    for u, c in lin.items():
                        eq.setdefault(kk, {}); eq[kk][u] = (eq[kk].get(u, 0) + c) % P
                f = F(z)
                for kk in set(eq) | set(f): rows.append((eq.get(kk, {}), f.get(kk, 0) % P))
    N = len(keys)
    # sparse Gaussian elimination
    pivrows = {}   # col -> (row dict, rhs)
    for r, b in rows:
        r = dict(r)
        while True:
            r = {k: v for k, v in r.items() if v}
            if not r: 
                if b % P: raise ValueError("inconsistent homotopy system")
                break
            col = min(r)
            if col in pivrows:
                pr, pb = pivrows[col]; f_ = r[col]
                for k, v in pr.items(): r[k] = (r.get(k, 0) - f_ * v) % P
                b = (b - f_ * pb) % P
            else:
                iv = pow(r[col], P-2, P); r = {k: v * iv % P for k, v in r.items()}; b = b * iv % P
                pivrows[col] = (r, b); break
    sol = [0]*N
    for col in sorted(pivrows, reverse=True):
        r, b = pivrows[col]
        sol[col] = (b - sum(v * sol[k] for k, v in r.items() if k != col)) % P
    return {keys[i]: sol[i] for i in range(N)}
def make_phi(PHI):
    def basic(be, al, ga):
        out = {}
        for l in range(n):
            if not al[l]: continue
            u = PHI.get((be, al, ga, l))
            if u is None: raise KeyError((be, al, ga))
            if not u: continue
            left = tuple(al[k] if k > l else 0 for k in range(n)); right = tuple(al[k] if k < l else 0 for k in range(n))
            nb = tuple(be[k] + ga[k] + (1 if k == l else 0) for k in range(n))
            add(out, (left, nb, right), u)
        return out
    return basic
def delta(beta):
    """Delta_K(eps_beta) = sum_{a+g=beta} prod_{k<l} q_kl^{g_k a_l} eps_a (x) eps_g"""
    out = []
    for a in itertools.product(*[range(b+1) for b in beta]):
        g = tuple(beta[i] - a[i] for i in range(n)); c = 1
        for k in range(n):
            for l in range(k+1, n): c = c * pow(q(k, l), g[k] * a[l], P) % P
        out.append((tuple(a), g, c))
    return out
def circ(f, g, rho, basic):
    """(f o g)(eps_rho) in Lambda: f = (gam, kap), g = (alp, bet) meaning x^gam eps*_kap etc.
    f o g = f phi (1 (x) g (x) 1)(Delta (x) 1) Delta"""
    gam, kap = f; alp, bet = g
    out = {}
    for rp, rpp, c1 in delta(rho):
        for nu1, nu2, c2 in delta(rp):
            if nu2 != bet: continue
            sgn = (-1) ** (sum(nu1) * sum(bet))
            # element eps_nu1 (x) x^alp eps_rpp
            z = {(Z, nu1, alp, rpp, Z): c1 * c2 * sgn % P}
            for (a, mu, b), v in phi(z, basic).items():
                if mu != kap: continue
                r1 = mono_mul(a, gam)
                if not r1: continue
                r2 = mono_mul(r1[1], b)
                if not r2: continue
                add(out, r2[1], v * r1[0] * r2[0])
    return out
def bracket_vec(f, g, w, basic):
    """[f, g] = f o g + g o f in degree 3, weight w: coefficients on the basis x^a' eps*_{a'+w}"""
    B3 = H.basis(3, w); vec = []
    for al3, rho in B3:
        o1 = circ(f, g, rho, basic); o2 = circ(g, f, rho, basic)
        v = (o1.get(al3, 0) + o2.get(al3, 0)) % P
        # any output monomial other than al3 would be outside the weight -- sanity
        vec.append(v)
    return vec
def run(branches, seed=1, label=''):
    rng = random.Random(seed); nag = ndis = wag = wdis = 0; dis = []
    for bi in branches:
        b = H.B[bi-1]; qv = H.branch_Q(b, rng); set_q(qv)
        basic = make_phi(solve_phi())
        live = [tuple(g) for g in b['live'] if any(g)]
        byw = defaultdict(list)
        for a_, c_ in itertools.combinations_with_replacement(range(len(live)), 2):
            g, d = live[a_], live[c_]; w = tuple(x+y for x, y in zip(g, d))
            B2g = H.basis(2, g); B2d = H.basis(2, d); B3 = H.basis(3, w)
            rows = []
            for i, fg in enumerate(B2g):
                for j, fd in enumerate(B2d):
                    if g == d and j < i: continue
                    rows.append(bracket_vec(fg, fd, w, basic) if B3 else [])
            lw = H.livew(w, qv) and len(B3) > 0
            rg = H.rank_modp(rows) if lw else 0
            if lw: byw[w].extend(rows)
            x, y = sorted([H.GI[g], H.GI[d]]); re = H.PB[(bi, x, y)]
            if rg == re: nag += 1
            else:
                ndis += 1
                if len(dis) < 6: dis.append((bi, g, d, rg, re))
        ws = set(tuple(x+y for x, y in zip(live[a_], live[c_])) for a_, c_ in itertools.combinations_with_replacement(range(len(live)), 2))
        for w in ws:
            rf = H.rank_modp(byw[w]) if w in byw else 0
            if rf == H.PW.get((bi, w), 0): wag += 1
            else: wdis += 1
    print("%s: pairs agree %d disagree %d | joint spans agree %d disagree %d" % (label, nag, ndis, wag, wdis)); print(dis)
if __name__ == '__main__':
    which = sys.argv_orig = None
    import os
    lo, hi = int(os.environ.get('LO', 1)), int(os.environ.get('HI', len(H.B)))
    run(range(lo, hi+1), label='NW with solved phi, branches %d..%d' % (lo, hi))
