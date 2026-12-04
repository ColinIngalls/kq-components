"""D4 cosets: b1198 (subtorus, q23 = 1) and b1199 (q12, q13, q23 negated).  For each of the 24 permutations pi of
x1..x4, compute pi(L) for L = b1198 and test whether pi(L) = b1199, exactly: both are cosets z^rho * t^E of a 2-dim
subtorus; pi permutes the q_ij (q_ji = 1/q_ij), so pi(L) is again a coset with rho' = pi(rho) = 0.  Equality of cosets
<=> same subtorus and rho differences in the subtorus (checked by sampling exact rational points + membership).
Also the S4-invariant: number of pairs {i,j} with q_ij = 1 at the generic point.  Also: D7 twisted cosets."""
import json, itertools, sys
from fractions import Fraction
sys.path.insert(0, '..')
B = json.load(open('../branches.json'))
PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; PI = {p: k for k, p in enumerate(PAIRS)}
def point(b, t, z):
    """exact point: q_j = z^rho_j * prod t_i^E_ji (z = -1 for N = 2)"""
    return [ (z ** b['rho'][j]) * __import__('math').prod(Fraction(t[i]) ** b['E'][j][i] for i in range(b['dim'])) for j in range(6)]
def permute(q, pi):
    """(pi.Q)_{pi(i) pi(j)} = q_ij"""
    out = [None]*6
    for (i, j), k in PI.items():
        a, b_ = pi[i], pi[j]
        if a < b_: out[PI[(a, b_)]] = q[k]
        else: out[PI[(b_, a)]] = 1 / q[k]
    return out
def on_locus(q, b):
    """exact membership of q in the closure of branch b: q = z^rho t^E for some t (solve for t from two coordinates
    with unimodular minor, then check all six)"""
    E = b['E']; z = -1 if b['N'] == 2 else None
    for j1, j2 in itertools.combinations(range(6), 2):
        M = [[E[j1][0], E[j1][1]], [E[j2][0], E[j2][1]]]
        det = M[0][0]*M[1][1] - M[0][1]*M[1][0]
        if abs(det) != 1: continue
        # log-linear: (t1, t2) from q_j1 / z^rho, q_j2 / z^rho via the inverse matrix (integer)
        y1 = q[j1] / (z ** b['rho'][j1]); y2 = q[j2] / (z ** b['rho'][j2])
        inv = [[M[1][1]*det, -M[0][1]*det], [-M[1][0]*det, M[0][0]*det]]
        def pw(y, e): return y ** e
        t1 = pw(y1, inv[0][0]) * pw(y2, inv[0][1]); t2 = pw(y1, inv[1][0]) * pw(y2, inv[1][1])
        return all(q[j] == (z ** b['rho'][j]) * t1 ** E[j][0] * t2 ** E[j][1] for j in range(6))
    raise ValueError("no unimodular minor")
Lp, Lm = B[1198], B[1199]
pts = [point(Lp, (Fraction(2), Fraction(3)), -1), point(Lp, (Fraction(5, 7), Fraction(-11, 3)), -1)]
ptsm = [point(Lm, (Fraction(2), Fraction(3)), -1), point(Lm, (Fraction(5, 7), Fraction(-11, 3)), -1)]
assert all(on_locus(p, Lp) for p in pts) and all(on_locus(p, Lm) for p in ptsm)
hits = 0
for pi in itertools.permutations(range(4)):
    for p in pts:
        if on_locus(permute(p, pi), Lm): hits += 1; print("HIT", pi)
    for p in ptsm:
        if on_locus(permute(p, pi), Lp): hits += 1; print("HIT (reverse)", pi)
print("D4: permutations mapping a rational point of b1198 into b1199 or back: %d of 24 x 4 tests" % hits)
print("  number of pairs with q_ij = 1 at the points: b1198", [sum(1 for x in p if x == 1) for p in pts],
      " b1199", [sum(1 for x in p if x == 1) for p in ptsm], " (q_ij = -1:", [sum(1 for x in p if x == -1) for p in ptsm], ")")
print("  b1198 contains Q = 1:", on_locus([Fraction(1)]*6, Lp), "  b1199 contains Q = 1:", on_locus([Fraction(1)]*6, Lm))
# D7 twisted cosets: b0032, b0033 (N = 3): rho, and Galois zeta -> zeta^2 maps rho -> 2 rho mod 3
for i in (31, 32, 33):
    print("b%04d N %d rho %s E %s live %s" % (i, B[i]['N'], B[i]['rho'], B[i]['E'], B[i]['live']))
r32, r33 = B[32]['rho'], B[33]['rho']
print("D7: 2*rho(b0032) mod 3 == rho(b0033):", [2*x % 3 for x in r32] == [x % 3 for x in r33], " same E:", B[32]['E'] == B[33]['E'])
