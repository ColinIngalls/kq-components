"""Exact arithmetic in Z[zeta_N] (integer coefficient lists modulo the cyclotomic polynomial Phi_N), and integer
linear algebra (left kernel over Z by unimodular row reduction)."""
from functools import lru_cache
def pdiv(a, b):              # exact division of integer polynomials (lists, low degree first), b monic
    a = a[:]; q = [0]*(max(len(a)-len(b)+1, 1))
    for i in range(len(a)-len(b), -1, -1):
        c = a[i+len(b)-1]
        if c:
            q[i] = c
            for k in range(len(b)): a[i+k] -= c*b[k]
    return q, a
@lru_cache(None)
def phi(N):
    p = [-1] + [0]*(N-1) + [1]
    for d in range(1, N):
        if N % d == 0:
            q, r = pdiv(p, list(phi(d))); assert not any(r); p = q
    while p and p[-1] == 0: p.pop()
    return tuple(p)
def red(a, N):
    f = list(phi(N)); D = len(f)-1; a = a[:] + [0]*max(0, D-len(a))
    for i in range(len(a)-1, D-1, -1):
        c = a[i]
        if c:
            for k in range(D+1): a[i-D+k] -= c*f[k]
    return tuple(a[:D])
def from_powers(dct, N):     # {a: c} -> sum c zeta^a
    v = [0]*N
    for a, c in dct.items(): v[a % N] += c
    return red(v, N)
def mul(a, b, N):
    v = [0]*(len(a)+len(b))
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): v[i+j] += x*y
    return red(v, N)
def one(N): return red([1], N)
def scal(c, N): return red([c], N)
def iszero(a): return not any(a)
def left_kernel(A):
    """Z-basis of {n in Z^m : n A = 0}, A an m x k integer matrix (list of rows)."""
    m = len(A); k = len(A[0]) if A else 0
    M = [list(A[i]) + [1 if j == i else 0 for j in range(m)] for i in range(m)]
    r = 0
    for c in range(k):
        while True:
            nz = [i for i in range(r, m) if M[i][c]]
            if not nz: break
            p = min(nz, key=lambda i: abs(M[i][c])); M[r], M[p] = M[p], M[r]
            done = True
            for i in range(r+1, m):
                if M[i][c]:
                    f = M[i][c] // M[r][c]; M[i] = [x - f*y for x, y in zip(M[i], M[r])]
                    if M[i][c]: done = False
            if done: r += 1; break
    return [row[k:] for row in M[r:]]
