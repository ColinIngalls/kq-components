"""make_kur.py (2026-10-29, Nookala §4): relative Kuranishi scheme over each stratum branch of dim >= 2 (one per S4 class
of (live set, N, rho)).  Writes jobs/b<idx>.m2.  Unknowns: branch torus u (q_r = z^rho_r u^E_r), relation coefficients
c (chart: x_b x_a (b>a) columns = identity; c on x_a x_b (a<b, other pairs) and x_a^2 with weight in the N-span W* of
S\{0}; weight-0 c's on own x_i x_j if 0 is a nontrivial combo), syzygy chart Y (sigma = sigma0(u) + Y, Y = 0 on 4 pivot
columns, entry allowed iff deg(row) - w_s in W* u {0}).  Equations sigma S3(c) = 0.  minimalPrimes, keep components."""
import json, itertools, os, sys

def cycpoly(N):
    # N-th cyclotomic polynomial in z, as an M2 string (coefficient lists, lowest degree first)
    def phi(n):
        p = [-1] + [0]*(n-1) + [1]
        for d in range(1, n):
            if n % d == 0:
                q, r = [], p[:]
                dv = phi(d)
                while len(r) >= len(dv):
                    c = r[-1] // dv[-1]; k = len(r) - len(dv); q.insert(0, c)
                    for i, a in enumerate(dv): r[i+k] -= c*a
                    r.pop()
                p = q
        return p
    return '+'.join('(%d)*z^%d' % (c, i) for i, c in enumerate(phi(N)) if c)
B = json.load(open('../strata/branches.json'))
PAIRS = [(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
def e(i): return tuple(1 if k == i else 0 for k in range(1,5))
def add(*v): return tuple(sum(x) for x in zip(*v))
def neg(v): return tuple(-x for x in v)
def nspan(gens, bound=6, maxlen=8):
    S = {(0,0,0,0)}; fr = {(0,0,0,0)}; nontriv0 = False
    for _ in range(maxlen):
        nf = set()
        for v in fr:
            for g in gens:
                w = add(v, g)
                if max(abs(x) for x in w) > bound: continue
                if w == (0,0,0,0): nontriv0 = True
                if w not in S: nf.add(w)
        S |= nf; fr = nf
    return S, nontriv0
def canon(b):
    best = None
    for p in itertools.permutations(range(4)):
        L = sorted(tuple(g[p[i]] for i in range(4)) for g in b['live'])
        best = min(best, tuple(L)) if best else tuple(L)
    return (best, b['N'], b['codim'])
reps = {}
for idx, b in enumerate(B):
    if b['codim'] > 4: continue
    k = canon(b)
    reps.setdefault(k, []).append(idx)
# 'make_kur.py extra i j ...': jobs for the given branches only (index_extra.txt).  The (live set, N) key above ignores
# the torsion rho: at codim 4 it merges the trivial and nontrivial cosets of branches 25, 31, 1198 (10-29 orbit test,
# rho-aware): extra reps 26, 32 (33 = its Galois conjugate z -> z^2), 1199.
EXTRA = [int(x) for x in sys.argv[2:]] if sys.argv[1:2] == ['extra'] else None
if EXTRA: reps = {(i, B[i]['N'], B[i]['codim']): [i] for i in EXTRA}
os.makedirs('jobs', exist_ok=True)
index = []
for k, idxs in sorted(reps.items(), key=lambda kv: (kv[0][2], kv[1][0])):
    idx = idxs[0]; b = B[idx]
    S = [tuple(g) for g in b['live'] if any(g)]
    span, nt0 = nspan(S)
    d = b['dim']; N = b['N']
    u = ['u_%d' % (i+1) for i in range(d)]
    zval = None if N > 2 else ('1' if N == 1 else '(-1)')
    def qr(r):
        num, den = [], []
        z = ('z^%d' % b['rho'][r]) if N > 2 else ('(%s)^%d' % (zval, b['rho'][r]))
        num.append(z)
        for i in range(d):
            x = b['E'][r][i]
            if x > 0: num.append('%s^%d' % (u[i], x))
            if x < 0: den.append('%s^%d' % (u[i], -x))
        return '*'.join(num), ('*'.join(den) if den else '1')
    cvars, rels = [], []
    for r, (i, j) in enumerate(PAIRS):
        wr = add(e(i), e(j))
        num, den = qr(r)
        terms = {(j, i): den, (i, j): '(-(%s))' % num}
        for a in range(1,5):
            for bb in range(a,5):
                if (a, bb) == (i, j): continue
                g = add(e(a), e(bb), neg(wr))
                if g in span and g != (0,0,0,0):
                    c = 'c_%d' % (len(cvars)+1); cvars.append((c, r, a, bb, g)); terms[(a, bb)] = c
        if nt0:
            c = 'c_%d' % (len(cvars)+1); cvars.append((c, r, i, j, (0,0,0,0))); terms[(i, j)] = '(-(%s)+%s)' % (num, c)
        rels.append(terms)
    # row degrees of S3: R(x)V rows (r, cc) then V(x)R rows (r, a)
    rowdeg = [add(e(PAIRS[r][0]), e(PAIRS[r][1]), e(cc)) for r in range(6) for cc in range(1,5)] + \
             [add(e(PAIRS[r][0]), e(PAIRS[r][1]), e(a)) for r in range(6) for a in range(1,5)]
    ws = [add(e(i), e(j), e(kk)) for i, j, kk in itertools.combinations(range(1,5), 3)]
    allowedY = [[(rowdeg[R][0]-ws[s][0], rowdeg[R][1]-ws[s][1], rowdeg[R][2]-ws[s][2], rowdeg[R][3]-ws[s][3]) in span
                 for R in range(48)] for s in range(4)]
    name = 'b%04d' % idx
    with open('jobs/%s.m2' % name, 'w') as f:
        f.write('-- %s: branch %d, codim %d, N %d, live %s, S4-class size %d (branches %s)\n' % (name, idx, b['codim'], N, b['live'], len(idxs), idxs))
        f.write('-- W* = N-span of S minus 0 (|.| <= 6): %d weights; nontrivial 0: %s; #c = %d\n' % (len(span)-1, nt0, len(cvars)))
        f.write('cvars = %s;\n' % ('{' + ','.join('"%s r%d x%dx%d g%s"' % (c, r+1, a, bb, list(g)) for c, r, a, bb, g in cvars) + '}' if cvars else '{}'))
        zs = 'z, ' if N > 2 else ''
        cs = (', ' + ', '.join(c for c, *_ in cvars)) if cvars else ''
        f.write('A0 = QQ[%s%s];\n' % (zs, ', '.join(u)))
        f.write('CYCN = %d;\ncyc0 = %s;\n' % (N, 'ideal((%s)_A0)' % cycpoly(N) if N > 2 else 'ideal(0_A0)'))
        f.write('load "../kur_lib.m2";\n')
        f.write('NY = 4*48;\nallowedY = %s;\n' % ('{' + ','.join('{' + ','.join('true' if x else 'false' for x in row) + '}' for row in allowedY) + '}'))
        f.write('ROWS = %s;\n' % ('{' + ','.join('{' + ','.join(str(R) for R in range(48) if rowdeg[R] == ws[s]) + '}' for s in range(4)) + '}'))
        f.write('T = QQ[%s%s%s, %s];\n' % (zs, ', '.join(u), cs, ', '.join('y_%d' % (48*s+R+1) for s in range(4) for R in range(48) if allowedY[s][R])))
        f.write('cyc = %s;\n' % ('ideal((%s)_T)' % cycpoly(N) if N > 2 else 'ideal(0_T)'))
        f.write('RELS = {%s};\n' % ', '.join('{' + ','.join(rels[r].get((a, bb), '0') for a in range(1,5) for bb in range(1,5)) + '}' for r in range(6)))
        f.write('UV = {%s};\n' % ', '.join(u))
        f.write('CV = {%s};\n' % (', '.join(c for c, *_ in cvars)))
        f.write('runKur();\n')
    index.append((name, idx, b['codim'], N, len(S), len(cvars), len(idxs)))
with open('index_extra.txt' if EXTRA else 'index.txt', 'w') as f:
    for t in index: f.write('%s branch %d codim %d N %d nlive %d nc %d classsize %d\n' % t)
print(len(index), 'jobs')
