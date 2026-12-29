"""Independent checks for the 30-page Ingalls--Nookala draft of 29 December 2026.

Run with Python 3.10+ and SymPy 1.14.0 (including smith_normal_decomp).
  python ingalls_nookala_checks.py                 # all checks
  python ingalls_nookala_checks.py --bracket       # Sections 4 and 5
  python ingalls_nookala_checks.py --families      # Tables 4, 5, 7 and Remark 7.5.3

No input files or network access. All rank tests are exact. Keep assertions
enabled. This script does not run the authors' code, test the whole relative
deformation calculation, or establish global component counts by itself.

Conventions:
* The weight calculations use indices 0,1,2,3 internally. Exponents are
  ordered lexicographically by the six pairs. Coefficients are signs and
  Laurent exponent vectors. The zero exponent vector represents 1.
* The family calculation uses indices 1,...,4 as printed. A key 31 in a
  relation dictionary means x3 x1, a value {22: t} adds t x2^2 on the RHS.
  Matrices of relations and degree-three products have generators as rows.
* The cyclotomic test uses the rational 2-by-2 regular representation of a
  primitive cube root. The ranks over Q are twice the ranks over Q(zeta).
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product, permutations
from math import lcm
import argparse
from sympy import Matrix, ZZ, symbols, eye, zeros, simplify, kronecker_product
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp



# Internal-degree-zero cochains and the circle formula as printed.

n = 4
X = tuple(range(n))
P = list(combinations(X, 2))

def sub(A, B):
    return tuple((a - b for a, b in zip(A, B)))

def add(A, B):
    return tuple((a + b for a, b in zip(A, B)))

def H(b):
    return tuple((b[k] * b[l] for k, l in P))

def vec(I):
    return tuple((I.count(i) for i in X))
e = [vec((i,)) for i in X]

def nz(v):
    return tuple((i for i in X if v[i]))

def sign(L):
    return (-1) ** sum((a > b for a, b in combinations(L, 2)))

def bracket(I, J, g, d):
    B = Counter()
    for U, V, h in [(I, J, d), (J, I, g)]:
        for m, r in enumerate(U):
            O = U[:m] + U[m + 1:] + V
            if len(set(O)) == 3:
                B[tuple(sorted(O))] += sign(O) * (-1) ** m * h[r]
    return B

def circ(lhs, rhs):
    A, B = lhs
    a, b = rhs
    for r in X:
        if not (a[r] and B[r]):
            continue
        c = sub(add(a, A), e[r])
        if max(c) > 1:
            continue
        for j in range(B[r]):
            pre = B[:r] + (j,) + (0,) * (3 - r)
            post = (0,) * r + (B[r] - 1 - j,) + B[r + 1:]
            s = sum(pre) * (sum(b) + 1)
            exps = []
            for k, l in P:
                minus = plus = 0
                if l == r:
                    minus += a[k] * (post[r] + 1)
                if l <= r:
                    plus += b[k] * pre[l]
                if k >= r:
                    plus += post[k] * b[l]
                if k == r:
                    minus += a[l] * (pre[r] + 1)
                if k < r < l:
                    minus += a[k] * a[l] + a[l] * pre[k] + a[k] * post[l]
                if k < r:
                    minus -= a[k] * A[l]
                if k < r < l:
                    minus -= (A[k] + a[k]) * a[l]
                if k >= r:
                    minus -= A[k] * a[l]
                exps.append(plus + minus)
                s += minus
            yield (nz(c), (-1) ** s, tuple(exps))

def constraints(w):
    return tuple((tuple((w[k] if j == l else -w[l] if j == k else 0 for k, l in P)) for j in X if w[j] >= 0))

@lru_cache(None)
def lat(gs):
    rows = [v for g in gs for v in constraints(g)]
    T = hermite_normal_form(Matrix(rows).T)
    return tuple(((max((j for j, v in enumerate(col) if v)), tuple(map(int, col))) for col in reversed(T.T.tolist())))

def reduce(h, L):
    for j, b in L:
        q = h[j] // b[j]
        h = tuple((x - y * q for x, y in zip(h, b)))
    return h
C = [(vec(i), vec(j)) for i in P for j in combinations_with_replacement(X, 2)]
Wt = sorted(set((sub(b, a) for a, b in C)))



# Differential, homotopy and composition computed from the diagonal.

Z = (0,) * 4
unit = (1, (0,) * 6)

def mul(*xs):
    s, d = unit
    for t, x in xs:
        s *= t
        d = add(d, x)
    return (s, d)

def prod(a, b):
    c = add(a, b)
    lp = tuple((-a[j] * b[i] for i, j in P))
    return ((0 if max(c) > 1 else (-1) ** (sum(lp) % 2), lp), c)

def boundary(b):
    for i in X:
        if b[i]:
            yield ((1, tuple((b[k] if j == i else 0 for k, j in P))), e[i], sub(b, e[i]), Z)
            yield (((-1) ** sum(b), tuple((b[j] if k == i else 0 for k, j in P))), Z, sub(b, e[i]), e[i])

def phi(b, a, c):
    for l in X:
        if sum(b[l + 1:]) or sum(c[:l]) or (not a[l]):
            continue
        exp = tuple((a[j] * (b[l] + 1) if i == l else a[i] * (c[l] + 1) if j == l else a[i] * a[j] + a[j] * b[i] + a[i] * c[j] if i < l < j else 0 for i, j in P))
        s = (-1) ** (sum(b) + sum(exp))
        yield ((s, exp), tuple((v if j > l else 0 for j, v in enumerate(a))), add(add(b, c), e[l]), tuple((v if j < l else 0 for j, v in enumerate(a))))

def test(b, a, c):
    H = Counter()

    def acc(q, l, k, r):
        H[l, k, r, q[1]] += q[0]
    for q, l, k, r in phi(b, a, c):
        for p, x, kk, y in boundary(k):
            z, L = prod(l, x)
            w, R = prod(y, r)
            acc(mul(q, p, z, w), L, kk, R)
    for p, x, bb, y in boundary(b):
        v, A = prod(y, a)
        if v[0]:
            for q, l, k, r in phi(bb, A, c):
                z, L = prod(x, l)
                acc(mul(q, p, v, z), L, k, r)
    for p, x, cc, y in boundary(c):
        v, A = prod(a, x)
        if v[0]:
            for q, l, k, r in phi(b, A, cc):
                z, R = prod(r, y)
                acc(mul(q, p, v, z, ((-1) ** sum(b), unit[1])), l, k, R)
    if not any(b):
        acc((-1, unit[1]), a, c, Z)
    if not any(c):
        acc(unit, Z, b, a)
    return {i: v for i, v in H.items() if v}

def diag(a, b):
    return (1, tuple((b[i] * a[j] for i, j in P)))

def check_homotopy():
    num = 0
    for i in range(4):
        for A in combinations_with_replacement(range(8), i):
            b = vec(A)
            c = vec(tuple((x - 4 for x in A)))
            for a in product((0, 1), repeat=4):
                h = test(b, a, c)
                assert not h, (b, a, c, h)
                num += 1
    assert num == 2640
    print('Homotopy checks:', num)
    n = 0
    for lhs, rhs in product(C, repeat=2):
        A, B = lhs
        a, b = rhs
        formal = Counter()
        for k, sgn, q in circ(lhs, rhs):
            out = vec(k)
            tgt = add(sub(add(b, B), add(a, A)), out)
            formal[out, tgt, q] += sgn
        for l, r in [(Z, x) for x in e] + [(x, Z) for x in e]:
            h = mul(diag(add(l, b), r), diag(l, b))
            for m, x, k, y in phi(l, a, r):
                if k != B:
                    continue
                c, o = prod(x, A)
                d, t = prod(o, y)
                sg, q = mul(c, d, h, m)
                formal[t, add(add(l, b), r), q] -= sg
        assert not any(formal.values()), (lhs, rhs, formal)
        n += 1
    assert n == 3600
    print('Circle products:', n)



# Compare coefficients modulo the lattice of the three support conditions.

def check_laurent():
    counts = Counter()
    bad = []
    odd = []
    for x, y in product(C, repeat=2):
        (a, b), (A, B) = (x, y)
        g = sub(b, a)
        d = sub(B, A)
        w = add(g, d)
        if min(w) < -1:
            continue
        q = bracket(nz(a), nz(A), g, d)
        L = lat(tuple(sorted((g, d, w))))
        rr = defaultdict(list)
        for K, c, m in [*circ(x, y), *circ(y, x)]:
            rr[K].append((c, m))
        for K in combinations(X, 3):
            k = vec(K)
            b3 = add(w, k)
            if min(b3) < 0:
                continue
            counts['all'] += 1
            if rr[K]:
                counts['terms'] += 1
            if q[K]:
                counts['nonzero'] += 1
            if sum((c for c, m in rr[K])) != -q[K]:
                bad.append(('sum', x, y, K, rr[K], q[K]))
                continue
            if len(set((reduce(m, L) for c, m in rr[K]))) > 1:
                bad.append(('mismatch', x, y, K, rr[K], q[K]))
                continue
            if q[K]:
                m = rr[K][0][1]
                h = add(add(sub(H(b), H(a)), sub(H(B), H(A))), sub(H(k), H(b3)))
                z = add(add(m, m), h)
                if any(reduce(z, L)):
                    bad.append(('norm', x, y, K, rr[K], q[K], z, reduce(z, L)))
                if any((j % 2 for j in z)):
                    odd.append((x, y, K, z))
    assert not bad, bad[:2]
    assert counts['all'] == 6120
    print('Laurent coefficient checks:', counts, 'odd exponents:', len(odd))



# All generated lattices and their connected cosets. D = S M T.

W = [w for w in Wt if any(w)]
Z = (0,) * 4
R = {g: constraints(g) for g in W}

@lru_cache(None)
def ext(L, w):
    B = hermite_normal_form(Matrix(L + R[w]).T)
    return tuple((tuple(map(int, x)) for x in B.T.tolist()))

def lattices():
    h = {(): ()}
    q = [()]
    for L in q:
        for g in W:
            if g in h[L]:
                continue
            k = ext(L, g)
            if k in h:
                continue
            h[k] = h[L] + (g,)
            q.append(k)
    print('lattices', len(q), Counter(map(len, q)), flush=True)
    return h

def cosets(h):
    out = []
    sps = set()
    for L in h:
        r = len(L)
        if r == 0:
            out.append(((), (), (0,) * 6, 1, ()))
            sps.add(())
            continue
        M = Matrix(L).T
        D, S, T = smith_normal_decomp(M, domain=ZZ)
        S = [tuple(map(int, row)) for row in S.tolist()]
        den = [abs(int(D[i, i])) for i in range(r)]
        d = lcm(*den)

        def dot(a, b):
            return sum((x * y for x, y in zip(a, b)))

        def check(S, W):
            return all((not any((dot(a, b) for a in S[r:])) for b in R[W]))
        poss = [w for w in W if check(S, w)]
        for t in product(*[range(i) for i in den]):
            z = tuple((sum((d // den[i] * t[i] * S[i][j] for i in range(r))) for j in range(6)))
            supp = tuple((w for w in poss if not any((dot(z, x) % d for x in R[w]))))
            if any((ext(L, g) != L for g in supp)):
                continue
            sps.add(supp)
            out.append((L, tuple(S[r:]), z, d, supp))
    print('strata', len(out), Counter((len(L) for L, _, _, _, _ in out)), len(sps), 'nonidentity', sum((any((a % d for a in z)) for L, _, z, d, _ in out)), flush=True)
    return out

def pp(w, p):
    return tuple((w[i] for i in p))

def actvec(z, p):
    v = dict(zip(P, z))
    return tuple((v[p[i], p[j]] if p[i] < p[j] else -v[p[j], p[i]] for i, j in P))

def can(S):
    return min((tuple(sorted((pp(g, p) for g in S))) for p in permutations(X)))

def dot(a, b):
    return sum((x * y for x, y in zip(a, b)))

def occurs(w, free, z, d):
    return all((not any((dot(a, c) for a in free)) and dot(z, c) % d == 0 for c in constraints(w)))

def canon(L, free, z, d, S):
    u = can(S)
    p0 = [p for p in permutations(X) if tuple(sorted((pp(g, p) for g in S))) == u]
    R1 = Matrix([c for w in u for c in R[w]]).T if u else zeros(6, 0)
    D, B, T = smith_normal_decomp(R1, domain=ZZ)
    v = min((tuple((dot(a, actvec(z, p)) % d for a in B.T.tolist()[:len(L)])) for p in p0))
    return (u, v)

def check_counts(A, H):
    identity = Counter((len(L) for L in {tuple((tuple(r) for r in Matrix(L).rref()[0].tolist())) for L in H}))
    print('Identity components by codimension:', sorted(identity.items()))
    assert sum(identity.values()) == 203
    assert len(A) == 2105
    assert sum((not any((k % d for k in z)) for _, _, z, d, _ in A)) == 203
    low = Counter((len(x[0]) for x in {canon(*o): o for o in A if 0 < len(o[0]) <= 4}.values()))
    print('Nontrivial positive-codimension orbit counts up to codimension 4:', low)
    assert low == {2: 2, 3: 4, 4: 13}
    K = {can(S): len(L) for L, _, _, _, S in A}
    assert len(K) == 67
    for i in (0, 2, 3, 4, 5, 6):
        print('Table 2, codim', i, sorted(Counter((6 + sum((3 if g.count(0) == 2 else 1 for g in S)) for S in K if K[S] == i)).items()))
    print('Weight pairs with repeats:', sum((len(S) * (len(S) + 1) // 2 for *_, S in A)))
    print('Target weights before filtering:', sum((len({add(g, h) for g, h in combinations_with_replacement(S, 2)}) for *_, S in A)))
    print('Unit terms:', sum((sum((3 if g.count(0) == 2 else 1 for g in S)) for *_, S in A)))
    g = (-1, -1, 0, 2)
    h = (2, 0, -1, -1)
    Q = Counter()
    for L, free, z, d, S in A:
        if g not in S or h not in S:
            continue
        sig = (1, 0, 0, 0, 0, -1)
        uuv = (0, 2, 0, 0, 0, 1)
        assert not any((dot(row, sig) for row in free))
        if dot(sig, z) % d:
            key = 'minus'
        elif occurs(add(g, h), free, z, d):
            key = 'plus: pole'
        elif all((not dot(row, uuv) for row in free)) and 2 * (dot(z, uuv) % d) == d:
            key = 'plus: theta zero'
        else:
            key = 'plus: nonzero correction'
        Q[key] += 1
    print('D6 cosets from the characters and theta formula:', Q)
    assert Q == {'minus': 51, 'plus: pole': 11, 'plus: theta zero': 11, 'plus: nonzero correction': 3}



# In bit rows, bit zero is the RHS. Choose square roots on one lift of each coset.

def check_signs(A):
    sg = defaultdict(list)
    xvars = {}

    def mask(i):
        if i not in xvars:
            xvars[i] = 2 ** (len(xvars) + 1)
        return xvars[i]
    for x, y in combinations_with_replacement(C, 2):
        (a, b), (A1, B) = (x, y)
        g = sub(b, a)
        d = sub(B, A1)
        w = add(g, d)
        if min(w) < -1:
            continue
        q = bracket(nz(a), nz(A1), g, d)
        rr = defaultdict(list)
        for K, c, m in [*circ(x, y), *circ(y, x)]:
            rr[K].append((c, m))
        for K in q:
            if q[K] == 0:
                continue
            k = vec(K)
            b3 = add(w, k)
            if min(b3) < 0:
                continue
            m = rr[K][0][1]
            h = add(add(sub(H(b), H(a)), sub(H(B), H(A1))), sub(H(k), H(b3)))
            z1 = add(add(m, m), h)
            v = mask(x) ^ mask(y) ^ mask((k, b3))
            sg[tuple(sorted((g, d)))].append((w, z1, v, x, y, K))

    def okay(s):
        mat = {}
        for i in s:
            while i > 1 and i.bit_length() in mat:
                i ^= mat[i.bit_length()]
            if i == 1:
                return False
            if i:
                mat[i.bit_length()] = i
        return True
    c = Counter()
    force = [mask(x) for x in C if x[0] == x[1]]
    for L, free, z, d, S in A:
        rows = []
        targets = set()
        for g, h in combinations_with_replacement(S + (Z,), 2):
            w = add(g, h)
            if min(w) < -1:
                continue
            if not occurs(w, free, z, d):
                continue
            obstructed = False
            for _, ch, v, x, y, K in sg[tuple(sorted((g, h)))]:
                num = dot(z, ch)
                assert num % d == 0
                rows.append(v ^ num // d % 2)
                obstructed = True
            if g != Z and h != Z:
                c['obstructed'] += int(obstructed)
                targets.add(w)
        c['targets'] += len(targets)
        c['solved'] += int(okay(rows))
        c['fix_E'] += int(okay(rows + force))
        c['trivial'] += int(all((n % 2 == 0 for n in rows)))
    print('Sign systems and obstructions:', c)
    assert c['obstructed'] == 1476 and c['fix_E'] == len(A)



# Grassmannian tangent test and parameter derivatives over the rationals.

I = list(range(1, 5))
pairs = list(combinations(I, 2))
end = list(combinations_with_replacement(I, 2))
u, v, t, s, w, z, a, b = symbols('u v t s w z a b')

def V(i, j):
    return 4 * (i - 1) + j - 1

def family(name):
    m = {}
    if name == 'D1':
        q = [u, 1 / u, u, v / u ** 4, u ** 2 / v, v]
        m = {32: {11: t}, 43: {11: s}}
    if name == 'D2':
        q = [u, u ** 6 * v, 1 / u ** 6 / v, u, u ** (-3), v]
        m = {31: {22: t}, 43: {11: s}}
    if name == 'D3':
        q = [u ** 2 * v ** 2, 1 / u / v, u * v, u ** (-5) * v ** (-4), u, v]
        m = {32: {14: t}, 43: {11: s}}
    if name.startswith('D4'):
        h = -1 if '-' in name else 1
        q = [h / u, h * v / u ** 2, u / v, h, u, v]
        m = {31: {24: t}, 43: {12: s}}
    if name == 'D5':
        q = [u ** (-2), v / u ** 3, u ** 3 / v, u, u ** 3, v]
        m = {31: {24: t}, 43: {11: s}}
    if name.startswith('D6'):
        h = -1 if '-' in name else 1
        q = [h * v, u, 1 / u, 1 / u / v ** 2, u, v]
        k = (u ** 2 * v + 1) / (u * v ** 2 * (u ** 2 * v - 1)) if h == 1 else -1 / (u * v ** 2)
        m = {21: {44: t}, 43: {11: s}, 32: {14: 0 if 'n' in name else k * t * s}}
    if name.startswith('D7'):
        h = z if '*' in name else 1
        q = [h / u, v, 1 / v, h * u, u, v]
        m = {31: {44: t}, 41: {33: s}, 43: {11: w}}
    if name == 'D8':
        q = [-1, u ** 3 / v / (u ** 2 - s ** 2), v / u, u / (u ** 2 - s ** 2), u, v * (1 + s ** 2 / u ** 2)]
        m = {21: {34: 2 * v * s / u}, 31: {23: s / (u ** 2 - s ** 2)}, 41: {24: -v * s / u ** 2}, 32: {13: u ** 2 * s / v / (u ** 2 - s ** 2)}, 42: {14: -s}, 43: {11: -1, 22: -1}}
    if name == 'F1':
        q = [u, a ** 2 / u, a, v, b, 1 / b]
        m = {32: {44: t}}
    if name == 'F2':
        q = [u, 1 / (v * a * b), a, v, b, a * b]
        m = {21: {34: t}}
    if name in ('F3-', 'G', 'F3+'):
        q = [u, 1 / u, -1 if '-' in name else 1, v, b, 1 / b]
        m = {32: {44: t, 11: s, 14: w if name == 'G' else 0}}
    R = zeros(6, 16)
    for row, ((i, j), qij) in enumerate(zip(pairs, q)):
        R[row, V(j, i)] = 1
        R[row, V(i, j)] = -qij
        for ij, p in m.get(10 * j + i, {}).items():
            R[row, V(*divmod(ij, 10))] = -p
    return R

def cubic(R):
    return Matrix.vstack(kronecker_product(R, eye(4)), kronecker_product(eye(4), R))

def dm(A):
    return A.to_DM().to_field()

def rank(A):
    return dm(A).rank()

def ns(A):
    return dm(A).nullspace().to_Matrix()

def reduce2(R, Y):
    return Y - Y[:, [V(j, i) for i, j in pairs]] * R

def flat(Y):
    return Y[:, [V(i, j) for i, j in end]].reshape(60, 1)

def derivs(R):
    K = kronecker_product
    for i in range(16):
        a = zeros(4)
        a[i] = 1
        yield flat(reduce2(R, R * (K(a, eye(4)) + K(eye(4), a))))

def certified(name, pt):
    r = family(name)
    R = r.subs(pt)
    C = cubic(R)
    L = ns(C.T)
    N = ns(C).T
    assert L.rows == 4, name
    D = []
    for i in range(6):
        for j, k in end:
            B = zeros(6, 16)
            B[i, V(j, k)] = 1
            D.append((dm(L) * dm(cubic(B)) * dm(N)).to_Matrix().reshape(80, 1))
    D = Matrix.hstack(*D)
    G = Matrix.hstack(*derivs(R))
    P = Matrix.hstack(*(flat(r.diff(c).subs(pt)) for c in pt.keys() if c != z))
    rd = rank(D)
    rg = rank(G)
    rp = rank(G.row_join(P))
    print(name, 'r3', rank(C), 'differential', rd, 'tangent', 60 - rd, 'orbit', rg, 'orbit+params', rp, 'HH2', 60 - rd - rg, 'KSrank', rp - rg, 'Dparams=0', (D * P).is_zero_matrix, flush=True)
    assert (D * P).is_zero_matrix and (D * G).is_zero_matrix
    assert 60 - rd - rp == (1 if name == 'F3+' else 0), name



# Twisted D7. The conjugate is checked by the same number-field calculation.

def reg(M):
    Z = Matrix([[0, -1], [1, -1]])
    K = kronecker_product
    m0 = M.subs(z, 0)
    assert M.expand() == (m0 + z * (M.subs(z, 1) - m0)).expand()
    return K(m0, eye(2)) + K(M.subs(z, 1) - m0, Z)

def check_cyclotomic():
    r = family('D7*')
    pt = {u: 2, v: 3, s: 1, w: 1, t: 1}
    R = r.subs(pt)
    C = reg(cubic(R))
    L = ns(C.T)
    N = ns(C).T
    data = []
    for i in range(6):
        for j, k in end:
            B = zeros(6, 16)
            B[i, V(j, k)] = 1
            cb = cubic(B)
            for b in (1, z):
                data.append((dm(L) * dm(reg(b * cb)) * dm(N)).to_Matrix().reshape(320, 1))
    D = Matrix.hstack(*data)
    G = Matrix.hstack(*derivs(R))
    P = Matrix.hstack(*(flat(r.diff(c).subs(pt)) for c in pt))

    def reducez(M):
        a = M.subs(z, 0)
        b = M.subs(z, 1)
        c = M.subs(z, -1)
        return a - (b + c - 2 * a) / 2 + z * ((b - c) / 2 - (b + c - 2 * a) / 2)
    G = reg(reducez(G))
    P = reg(reducez(P))
    print('D7 twisted: ranks over QQ (double)', rank(C), rank(D), rank(G), rank(G.row_join(P)), (D * P).is_zero_matrix, (D * G).is_zero_matrix)
    assert (rank(C), rank(D), rank(G), rank(G.row_join(P))) == (88, 86, 28, 34)
    assert (D * P).is_zero_matrix and (D * G).is_zero_matrix



# Unnormalized D8. Here t, b, a stand for t1, t2, t3, respectively.

def check_d8():
    m = t * b / (2 * v)
    n = t * a / (2 * v)
    r = m * n
    rr = family('D8').subs(s, 0)
    rr[0, V(3, 4)] = -t
    rr[1, V(1, 3)] = -u / v / (1 - r)
    rr[1, V(2, 3)] = m / u / (1 - r)
    rr[2, V(2, 4)] = -v * m / u
    rr[3, V(2, 3)] = -1 / u / (1 - r)
    rr[3, V(1, 3)] = u * n / v / (1 - r)
    rr[4, V(1, 4)] = -u * n
    rr[5, V(3, 4)] = -v * (1 + r)
    rr[5, V(1, 1)] = -a
    rr[5, V(2, 2)] = -b
    assert (rr.subs({b: -1, a: -1, t: 2 * v * s / u}) - family('D8')).applyfunc(simplify).is_zero_matrix
    assert rank(cubic(rr)) == 44
    print('Unnormalized D8 specializes correctly and has generic cubic rank 44.')

def check_families():
    pt = {u: 2, v: 3, t: 1, s: 1, w: 1, a: 5, b: 7}
    for name in ['F1', 'F2', 'F3-', 'G', 'F3+', 'D1', 'D2', 'D3', 'D4+', 'D4-', 'D5', 'D6+', 'D6-', 'D7', 'D8']:
        assert rank(cubic(family(name))) == 44, name
        certified(name, pt)
    for name in ['D6+n', 'D6-n']:
        assert rank(cubic(family(name).subs(pt))) == 46
    assert rank(cubic(family('D6+n').subs({u: -1, v: -1, t: 1, s: 1}))) == 44
    print('Naive D6: rank 46 for both signs at (2,3), rank 44 for plus at (-1,-1).')
    check_d8()
    check_cyclotomic()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--bracket", action="store_true", help="strata, homotopy, bracket and signs")
    parser.add_argument("--families", action="store_true", help="family and tangent matrix tests")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O so that the exact checks are enabled.")
    if args.bracket or not args.families:
        check_homotopy()
        check_laurent()
        lattices_found = lattices()
        pieces = cosets(lattices_found)
        check_counts(pieces, lattices_found)
        check_signs(pieces)
    if args.families or not args.bracket:
        check_families()
    print("All selected checks passed.")
