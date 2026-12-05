"""EXACT, per stratum over its function field Q(zeta_N)(t_1..t_d): the corrected Grimley bracket (closed form Q', on the
basis x^alpha eps*_beta of HH^2_0 and HH^3_0) versus the projected log bracket pi_Q{ , } on y^gamma E_I.
For every stratum: (1) every entry of the corrected bracket restricts to c * t^v (c in Z[zeta_N]) or 0;
(2) zero patterns agree; (3) is there a diagonal rescaling, i.e. nonzero lambda in the algebraic closure with
G_e = S_e * lambda(out) / (lambda(in1) lambda(in2)) for all entries?  Criterion (divisible group): for every integer
relation n among the equations (n A = 0, A the incidence matrix), prod (G_e/S_e)^{n_e} = 1.  Exact: the t-part is a
linear condition on exponents, the zeta-part an identity in Z[zeta_N]."""
import sys, os, itertools, json
sys.path.insert(0, '../grimfix'); HERE = os.getcwd(); os.chdir('../grimfix')
import io, contextlib
import harness as H, corrected as C, schouten as SB
os.chdir(HERE)
import cyc
T = H.bracket_table(C.coef)
B = H.B
def Sb(g, a1, d, a2):
    A = tuple(i for i in range(4) if a1[i]); Bq = tuple(i for i in range(4) if a2[i])
    return SB.bracket(g, A, d, Bq)
def restrict(poly, b):
    """Laurent poly in q (exponent 6-tuples) at the generic point q_j = zeta^rho_j t^E_j -> {v: Z[zeta] elt}"""
    N = b['N']; d = b['dim']; out = {}
    for ex, c in poly.items():
        a = sum(ex[j]*b['rho'][j] for j in range(6)) % N
        v = tuple(sum(ex[j]*b['E'][j][i] for j in range(6)) for i in range(d))
        out.setdefault(v, {}); out[v][a] = out[v].get(a, 0) + c
    res = {}
    for v, dct in out.items():
        e = cyc.from_powers(dct, N)
        if not cyc.iszero(e): res[v] = e
    return res
PAIRIDX = H.PI
def char_trivial(w, b):
    """w in C_Q exactly at the generic point of b (Remark CQ form; requires min(w) >= -1)"""
    if min(w) < -1: return False
    for l in range(4):
        if w[l] < 0: continue
        ex = [0]*6
        for k in range(4):
            if k == l or w[k] == 0: continue
            if k < l: ex[PAIRIDX[(k, l)]] += w[k]
            else: ex[PAIRIDX[(l, k)]] -= w[k]
        r = restrict({tuple(ex): 1}, b)
        if list(r.keys()) != [tuple([0]*b['dim'])] or r[tuple([0]*b['dim'])] != cyc.one(b['N']): return False
    return True
def analyse(bi, b):
    N = b['N']; live = [tuple(g) for g in b['live'] if any(g)]
    eqs = []; zp = []; nonmono = 0
    for a_, c_ in itertools.combinations_with_replacement(range(len(live)), 2):
        g, d = live[a_], live[c_]; w = tuple(x+y for x, y in zip(g, d))
        B3 = H.basis(3, w)
        if not B3 or not char_trivial(w, b): continue
        for i, (a1, b1) in enumerate(H.basis(2, g)):
            for j, (a2, b2) in enumerate(H.basis(2, d)):
                if g == d and j < i: continue
                o = T[(g, i, d, j)]; s = Sb(g, a1, d, a2)
                for al3, be3 in B3:
                    K = tuple(t for t in range(4) if al3[t])
                    G = restrict(o.get(al3, {}), b); sv = s.get(K, 0)
                    if len(G) > 1: nonmono += 1
                    if (not G) != (sv == 0): zp.append(((g, i), (d, j), (w, K), len(G), sv)); continue
                    if not G: continue
                    (v, c), = G.items()
                    eqs.append((('3', w, K), ('2', g, i), ('2', d, j), v, c, sv))
    nodes = sorted(set(x for e in eqs for x in e[:3]), key=str); ix = {x: k for k, x in enumerate(nodes)}
    A = []
    for e in eqs:
        row = [0]*len(nodes); row[ix[e[0]]] += 1; row[ix[e[1]]] -= 1; row[ix[e[2]]] -= 1; A.append(row)
    ker = cyc.left_kernel(A) if eqs else []
    bad = []
    for n in ker:
        tv = [sum(n[e]*eqs[e][3][i] for e in range(len(eqs))) for i in range(b['dim'])]
        lhs = cyc.one(N); rhs = cyc.one(N)
        for e, ne in enumerate(n):
            if ne > 0:
                for _ in range(ne): lhs = cyc.mul(lhs, eqs[e][4], N); rhs = cyc.mul(rhs, cyc.scal(eqs[e][5], N), N)
            elif ne < 0:
                for _ in range(-ne): rhs = cyc.mul(rhs, eqs[e][4], N); lhs = cyc.mul(lhs, cyc.scal(eqs[e][5], N), N)
        if any(tv) or lhs != rhs: bad.append((n, tv, lhs, rhs))
    return dict(neq=len(eqs), nodes=len(nodes), nker=len(ker), zp=zp, nonmono=nonmono, bad=bad, eqs=eqs, nodelist=nodes)
if __name__ == '__main__':
    LO = int(os.environ.get('LO', 1)); HI = int(os.environ.get('HI', len(B)))
    ok = 0; res = []
    for bi in range(LO, HI+1):
        r = analyse(bi, B[bi-1]); good = not r['zp'] and not r['bad'] and not r['nonmono']
        ok += good
        print("STRATUM %d codim %d N %d eqs %d nodes %d relations %d nonmonomial %d zero-pattern %d bad-relations %d %s"
              % (bi, B[bi-1]['codim'], B[bi-1]['N'], r['neq'], r['nodes'], r['nker'], r['nonmono'], len(r['zp']),
                 len(r['bad']), 'DIAGONAL_OK' if good else 'NO_DIAGONAL'), flush=True)
    print("SUMMARY strata %d..%d: diagonal rescaling exists on %d of %d" % (LO, HI, ok, HI-LO+1))
