"""EXACT, per stratum: with mu(x^alpha eps*_beta) = prod_{k<l} q_kl^{(beta_k beta_l - alpha_k alpha_l)/2} and square roots
q_j^{1/2} = zeta_{2N}^{rho_j} t^{E_j/2} on the stratum, every entry of the corrected bracket satisfies
G = -S * eps * mu_out/(mu_in mu_in') with eps = zeta_{2N}^m a constant root of unity.  Prints the values of eps, and whether signs suffice (fix-E: with the signs of the six E_ij fixed, Thm 5.3.2)."""
import os, sys
from fractions import Fraction as Fr
from collections import Counter
import exact_gauge0 as X0
X = X0.X; H = X.H; cyc = X.cyc
PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def f(a, b): return [Fr(b[k]*b[l] - a[k]*a[l], 2) for k, l in PAIRS]
def ab3(w, K):
    al = tuple(1 if t in K else 0 for t in range(4)); return al, tuple(al[t]+w[t] for t in range(4))
LO = int(os.environ.get('LO', 1)); HI = int(os.environ.get('HI', len(X.B)))
tot = Counter()
def f2solve(rows):
    piv = {}
    for vec, rhs in rows:
        v = vec | (rhs << 60000)
        while v & ((1 << 60000) - 1):
            lb = (v & -v).bit_length() - 1
            if lb in piv: v ^= piv[lb]
            else: piv[lb] = v; break
        else:
            if v: return False
    return True

for bi in range(LO, HI+1):
    b = X.B[bi-1]; N = b['N']; r = X.analyse(bi, b); vals = Counter(); rows = []; ids = {}
    for (n3, n2a, n2b, v, c, sv) in r['eqs']:
        _, w, K = n3; _, g, i = n2a; _, dd, j = n2b
        a1, b1 = H.basis(2, g)[i]; a2, b2 = H.basis(2, dd)[j]; a3, b3 = ab3(w, K)
        F3, F1, F2 = f(a3, b3), f(a1, b1), f(a2, b2)
        fx = [F3[k] - F1[k] - F2[k] for k in range(6)]
        zexp = sum(2*fx[k]*b['rho'][k] for k in range(6)); assert zexp.denominator == 1
        texp = tuple(sum(fx[k]*b['E'][k][i2] for k in range(6)) for i2 in range(b['dim']))
        assert tuple(Fr(x) for x in v) == texp, (bi, v, texp)
        N2 = 2*N; cc = [0]*N2
        for k, x in enumerate(c): cc[(2*k) % N2] += x
        m = None
        for mm in range(N2):
            t2 = [0]*N2; t2[(int(zexp) + mm) % N2] = -sv
            if cyc.red(cc, N2) == cyc.red(t2, N2): m = mm; break
        idx = [ids.setdefault(x, len(ids)) for x in (n3, n2a, n2b)]
        vec = (1 << idx[0]) ^ (1 << idx[1]) ^ (1 << idx[2])
        rows.append((vec, 1 if m == N else 0))
        vals[str(Fr(m, N2)) if m is not None else 'not a root of unity'] += 1
    tot.update(vals); tot['strata with eps = 1 throughout' if set(vals) <= {'0'} else 'strata with some eps != 1'] += 1
    sok = f2solve(rows); tot['signs alone suffice' if sok else 'signs alone do NOT suffice'] += 1
    # fix_E: the same system with the signs of the six weight-0 classes E_ij held at +1
    fix = [(1 << ids[x], 0) for x in ids if x[0] == '2' and x[1] == (0, 0, 0, 0)]
    fok = f2solve(rows + fix); tot['solvable with E_ij fixed' if fok else 'NOT solvable with E_ij fixed'] += 1
    print("STRATUM %d N %d eps (as fractions of a turn) %s signs-only %s fix-E %s" % (bi, N, dict(vals), sok, fok), flush=True)
print("SIGNS strata %d..%d:" % (LO, HI), dict(tot))
