"""Task 2: the cross terms [u, e_gamma] of eq. (ob) from the corrected formula, EXACT on every stratum.
u = sum_ij c_ij E_ij (weight 0; E_ij = x^{e_i+e_j} eps*_{e_i+e_j}).  For each stratum (generic point q = zeta^rho t^E) and
each weight gamma in its support, compute the matrix of u -> [u, e] (e running over the basis of HH^2_gamma, outputs in
the basis of HH^3_gamma) and its kernel; compare with the log-tangent space of the stratum, spanned by the columns
of E (c_ij = E[pair][i])."""
import os, sys, itertools
from fractions import Fraction as Fr
import exact_gauge0 as X0
X = X0.X; H = X.H; cyc = X.cyc
PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
Z = (0, 0, 0, 0)
def zero_basis_index(pair):
    al = tuple(1 if t in pair else 0 for t in range(4))
    for i, (a, b) in enumerate(H.basis(2, Z)):
        if a == al: return i
LO = int(os.environ.get('LO', 1)); HI = int(os.environ.get('HI', len(X.B)))
res = {'tangent_in_kernel': 0, 'tangent_not_in_kernel': 0, 'kernel_eq_tangent': 0, 'kernel_bigger': 0}
for bi in range(LO, HI+1):
    b = X.B[bi-1]; N = b['N']; d = b['dim']
    for g in [tuple(x) for x in b['live'] if any(x)]:
        for i, (a1, b1) in enumerate(H.basis(2, g)):
            outs = [al3 for al3, be3 in H.basis(3, g)]
            # M[pair][out] = restricted polynomial (dict v -> cyclo)
            M = {}
            for p in PAIRS:
                o = X.T[(Z, zero_basis_index(p), g, i)]
                M[p] = {al3: X.restrict(o.get(al3, {}), b) for al3 in outs}
            # tangent columns: sum_j E[j][c] * M[pair_j][out] must vanish exactly
            ok = True
            for c in range(d):
                for al3 in outs:
                    acc = {}
                    for jj, p in enumerate(PAIRS):
                        m = b['E'][jj][c]
                        if not m: continue
                        for v, e in M[p][al3].items():
                            acc[v] = tuple(x + m*y for x, y in zip(acc.get(v, (0,)*len(e)), e)) if v in acc else tuple(m*y for y in e)
                    if any(any(e) for e in acc.values()): ok = False
            res['tangent_in_kernel' if ok else 'tangent_not_in_kernel'] += 1
print("CROSS strata %d..%d: %s" % (LO, HI, res))
