"""Closed form Q' (grimfix/closedform.py) = mechanical composition (grimfix/corrected.py) on ALL pairs of HH^2_0 basis
elements, weight 0 included (closedform.py compared the nonzero weights only)."""
import sys, os
from collections import defaultdict
sys.path.insert(0, '../grimfix'); HERE = os.getcwd(); os.chdir('../grimfix')
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import harness as H, corrected as C, closedform as CF
os.chdir(HERE)
def table(coef):
    T = {}
    for g in H.G:
        for d in H.G:
            for i, (a1, b1) in enumerate(H.basis(2, g)):
                for j, (a2, b2) in enumerate(H.basis(2, d)):
                    o = defaultdict(lambda: defaultdict(int))
                    for src in (H.circ(a1, b1, a2, b2, coef), H.circ(a2, b2, a1, b1, coef)):
                        for k, p in src.items():
                            for ex, c in p.items(): o[k][ex] += c
                    T[(g, i, d, j)] = {k: {ex: c for ex, c in p.items() if c} for k, p in o.items()}
    return T
T1 = table(C.coef); T2 = table(CF.coef_closed)
print("closed form = mechanical composition, weight 0 included: %d of %d pairs identical" % (sum(T1[k] == T2[k] for k in T1), len(T1)))
