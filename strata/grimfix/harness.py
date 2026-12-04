"""Mod-p test harness: a bracket formula on HH^2_0 x HH^2_0 (Grimley basis x^alpha eps*_beta) vs the exact obstruction
ranks (PB, ../logs/t1_*.log) and joint spans (PW, ../logs/t1w_*.log) on all 2105 branches.
A formula is coef(r, x, rp, rpp, d, gam, kap, alp, bet) -> (sign, exponent tuple over the 6 q_ij) or None."""
import sys, json, glob, itertools, random, math
from collections import defaultdict
sys.path.insert(0, '..')
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import strata as S
from grimsym import qq, mq, basis, PI
G = [tuple(g) for g in S.G]; GI = {g: i+1 for i, g in enumerate(G)}
B = json.load(open('../branches.json'))
PB, PW = {}, {}
for f in glob.glob('../logs/t1_*.log'):
    for l in open(f):
        if l.startswith('PB '):
            _, bi, a, c, r = l.split(); PB[(int(bi), int(a), int(c))] = int(r)
for f in glob.glob('../logs/t1w_*.log'):
    for l in open(f):
        if l.startswith('PW '):
            parts = l.split(); bi = int(parts[1]); w = tuple(int(x) for x in ' '.join(parts[2:-1]).strip('[] ').split(','))
            PW[(bi, w)] = int(parts[-1])
def acc_mul(acc, f, e):
    s, ex = f
    if e == 0: return
    if s == -1 and e % 2: acc[0] = -acc[0]
    for k in range(6): acc[1][k] += ex[k] * e
def grimley_coef(r, x, rp, rpp, d, gam, kap, alp, bet, mod=None):
    """Thm 3.9 as printed; mod: dict {product index: callable returning a replacement exponent or None}"""
    n = 4; acc = [(-1) ** ((sum(d)) * (sum(bet) + 1)), [0]*6]
    P = [[] for _ in range(8)]
    for s in range(r): P[0].append((mq(s, r), alp[s] * (rp[r] - bet[r] + 1), (s, r)))
    for k, l in itertools.product(range(n), repeat=2):
        if k < l < r: P[1].append((qq(k, l), bet[k] * d[l], (k, l)))
    for k, l in itertools.product(range(n), repeat=2):
        if r < k < l: P[2].append((qq(k, l), rpp[k] * bet[l], (k, l)))
    for s in range(r+1, n): P[3].append((mq(r, s), alp[s] * (rpp[r] + 1), (r, s)))
    for t, u in itertools.product(range(n), repeat=2):
        if t < u and t != r and u != r: P[4].append((mq(t, u), alp[t] * (alp[u] + rpp[u]) + alp[t] * (rp[u] - bet[u]), (t, u)))
    for s in range(r):
        for v in range(s+1, n): P[5].append((mq(s, v), -alp[s] * gam[v], (s, v)))
    for v in range(r):
        for s in range(r+1, n): P[6].append((mq(v, s), -(gam[v] + alp[v]) * alp[s], (v, s)))
    for s in range(r+1, n):
        for v in range(r, s): P[7].append((mq(v, s), -gam[v] * alp[s], (v, s)))
    ctx = dict(r=r, x=x, rp=rp, rpp=rpp, d=d, gam=gam, kap=kap, alp=alp, bet=bet)
    for k in range(8):
        for f, e, ij in P[k]:
            if mod and k in mod:
                e = mod[k](ij, e, ctx)
            acc_mul(acc, f, e)
    return acc[0], tuple(acc[1])
def circ(gam, kap, alp, bet, coef):
    out = defaultdict(lambda: defaultdict(int)); n = 4
    for r in range(n):
        if alp[r] != 1: continue
        tot = [kap[l] + bet[l] - (1 if l == r else 0) for l in range(n)]
        if any(t < 0 for t in tot): continue
        if any((l != r and tot[l] < bet[l]) for l in range(n)): continue
        for x in range(bet[r], tot[r] + 1):
            rp = [tot[l] if l < r else (bet[l] if l > r else x) for l in range(n)]
            rpp = [tot[l] - rp[l] for l in range(n)]
            d = [rp[l] - bet[l] for l in range(n)]
            na = [alp[l] + gam[l] - (1 if l == r else 0) for l in range(n)]
            if any(v > 1 or v < 0 for v in na): continue
            c = coef(r, x, rp, rpp, d, gam, kap, alp, bet)
            if c is None: continue
            out[tuple(na)][c[1]] += c[0]
    return out
def bracket_table(coef):
    """{(g, i, d, j): {alpha3: poly}} for all nonzero weights g, d of HH^2 (Grimley basis index i, j)"""
    T = {}
    for g in G:
        if not any(g): continue
        for d in G:
            if not any(d): continue
            for i, (a1, b1) in enumerate(basis(2, g)):
                for j, (a2, b2) in enumerate(basis(2, d)):
                    o = defaultdict(lambda: defaultdict(int))
                    for src in (circ(a1, b1, a2, b2, coef), circ(a2, b2, a1, b1, coef)):
                        for k, p in src.items():
                            for ex, c in p.items(): o[k][ex] += c
                    T[(g, i, d, j)] = {k: {ex: c for ex, c in p.items() if c} for k, p in o.items()}
    return T
# ---- mod p points
NS = sorted(set(b['N'] for b in B)); L = 1
for N in NS: L = L * N // math.gcd(L, N)
def find_p(L, start=10**6):
    p = (start // L + 1) * L + 1
    while True:
        if all(p % k for k in range(2, int(p**0.5) + 1)): return p
        p += L
P = find_p(L)
def prim_root(p):
    fac = []; m = p - 1; k = 2
    while k * k <= m:
        if m % k == 0: fac.append(k)
        while m % k == 0: m //= k
        k += 1
    if m > 1: fac.append(m)
    for g in range(2, p):
        if all(pow(g, (p-1)//f, p) != 1 for f in fac): return g
GEN = prim_root(P)
def branch_Q(b, rng):
    N = b['N']; z = pow(GEN, (P-1)//N, P)
    t = [rng.randrange(2, P-1) for _ in range(b['dim'])]
    q = []
    for j in range(6):
        v = pow(z, b['rho'][j] % N, P)
        for i in range(b['dim']): v = v * pow(t[i], b['E'][j][i] % (P-1), P) % P
        q.append(v)
    return q
def ev(poly, q):
    s = 0
    for ex, c in poly.items():
        v = c
        for k in range(6):
            if ex[k]: v = v * pow(q[k], ex[k] % (P-1), P)
        s += v
    return s % P
def livew(w, q):
    if min(w) < -1: return False
    for l in range(4):
        if w[l] < 0: continue
        v = 1
        for k in range(4):
            if k == l or w[k] == 0: continue
            qkl = q[PI[(k, l)]] if k < l else pow(q[PI[(l, k)]], P-2, P)
            v = v * pow(qkl, w[k] % (P-1), P) % P
        if v != 1: return False
    return True
def rank_modp(rows):
    M = [r[:] for r in rows if any(r)]; rk = 0
    if not M: return 0
    nc = len(M[0])
    for c in range(nc):
        piv = next((i for i in range(rk, len(M)) if M[i][c] % P), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]; inv = pow(M[rk][c], P-2, P)
        for i in range(len(M)):
            if i != rk and M[i][c] % P:
                f = M[i][c] * inv % P; M[i] = [(a - f*b) % P for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk
def test(coef, label='', seed=1, verbose=5):
    T = bracket_table(coef); rng = random.Random(seed)
    nag = ndis = 0; wag = wdis = 0; q1ag = q1dis = 0; dis = []
    for bi, b in enumerate(B, 1):
        q = branch_Q(b, rng)
        isQ1 = all(v == 1 for v in q)
        live = [tuple(g) for g in b['live'] if any(g)]
        byw = defaultdict(list)
        for a, c in itertools.combinations_with_replacement(range(len(live)), 2):
            g, d = live[a], live[c]; w = tuple(x+y for x, y in zip(g, d))
            B3 = [al for al, be in basis(3, w)]
            rows = []
            for i in range(len(basis(2, g))):
                for j in range(len(basis(2, d))):
                    if g == d and j < i: continue
                    o = T[(g, i, d, j)]
                    for k in o: assert k in B3
                    rows.append([ev(o.get(k, {}), q) for k in B3])
            lw = livew(w, q) and len(B3) > 0
            rg = rank_modp(rows) if lw else 0
            if lw: byw[w].extend(rows)
            x, y = sorted([GI[g], GI[d]]); re = PB[(bi, x, y)]
            if rg == re: nag += 1
            else:
                ndis += 1
                if len(dis) < verbose: dis.append((bi, b['codim'], b['N'], g, d, w, rg, re))
            if isQ1:
                if rg == re: q1ag += 1
                else: q1dis += 1
        # joint spans: over every w that receives some pair (incl. non-live -> 0)
        ws = set(tuple(x+y for x, y in zip(live[a], live[c])) for a, c in itertools.combinations_with_replacement(range(len(live)), 2))
        for w in ws:
            rf = rank_modp(byw[w]) if w in byw else 0
            re = PW.get((bi, w), 0)
            if rf == re: wag += 1
            else: wdis += 1
    print("%s: pairs agree %d disagree %d | joint spans agree %d disagree %d | Q=1 pairs agree %d disagree %d"
          % (label, nag, ndis, wag, wdis, q1ag, q1dis))
    for x in dis: print("   dis: branch %d codim %d N %d g %s d %s w %s formula %d exact %d" % x)
    return ndis, wdis
if __name__ == '__main__':
    print("p =", P, "L =", L)
    test(grimley_coef, 'Grimley Thm 3.9 as printed')
