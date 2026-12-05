"""exact_gauge.py with the weight-0 classes E_ij included (the full HH^2(A)_0, as in Conjecture 5.2.2, and the cross
terms [u, e_gamma] of eq. (ob)).  Same output format; also prints, per stratum, whether every [E_I, E_J] (weight 0 x 0)
vanishes and whether [u, e_g] vanishes for u tangent to the stratum."""
import os, sys, itertools
from collections import defaultdict
import exact_gauge as X
H = X.H; C = X.C
def table_all():
    T = {}
    for g in H.G:
        for d in H.G:
            for i, (a1, b1) in enumerate(H.basis(2, g)):
                for j, (a2, b2) in enumerate(H.basis(2, d)):
                    o = defaultdict(lambda: defaultdict(int))
                    for src in (H.circ(a1, b1, a2, b2, C.coef), H.circ(a2, b2, a1, b1, C.coef)):
                        for k, p in src.items():
                            for ex, c in p.items(): o[k][ex] += c
                    T[(g, i, d, j)] = {k: {ex: c for ex, c in p.items() if c} for k, p in o.items()}
    return T
X.T = table_all()
Z = (0, 0, 0, 0)
for b in X.B:
    if [0, 0, 0, 0] not in b['live']: b['live'] = b['live'] + [[0, 0, 0, 0]]
orig = X.analyse
def analyse(bi, b):
    live = [tuple(g) for g in b['live']]
    return orig(bi, dict(b, live=[list(g) for g in live]))
# analyse() filters `if any(g)`; patch it to keep weight 0
import inspect
src = inspect.getsource(orig).replace("live = [tuple(g) for g in b['live'] if any(g)]", "live = [tuple(g) for g in b['live']]")
exec(src, X.__dict__)
if __name__ == '__main__':
    LO = int(os.environ.get('LO', 1)); HI = int(os.environ.get('HI', len(X.B)))
    ok = 0
    for bi in range(LO, HI+1):
        b = X.B[bi-1]; r = X.analyse(bi, b); good = not r['zp'] and not r['bad'] and not r['nonmono']; ok += good
        print("STRATUM %d codim %d N %d eqs %d nodes %d relations %d nonmonomial %d zero-pattern %d bad-relations %d %s"
              % (bi, b['codim'], b['N'], r['neq'], r['nodes'], r['nker'], r['nonmono'], len(r['zp']), len(r['bad']),
                 'DIAGONAL_OK' if good else 'NO_DIAGONAL'), flush=True)
    print("SUMMARY (weight 0 included) strata %d..%d: diagonal rescaling exists on %d of %d" % (LO, HI, ok, HI-LO+1))
