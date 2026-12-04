"""log Schouten bracket (b), copied from ../bracket_b.py"""
import itertools
TRIS = list(itertools.combinations(range(4), 3))
def wedge3(u, v):
    """u: 1-vector dict {i: c}, v: 2-vector dict {(i,j): c} (i<j) -> 3-vector dict {K: c}"""
    out = {}
    for i, a in u.items():
        for (j, k), b in v.items():
            if i in (j, k): continue
            idx = sorted([i, j, k]); perm = [i, j, k]
            # sign of the permutation sorting perm
            sgn = 1
            p = perm[:]
            for x in range(3):
                for y in range(2 - x):
                    if p[y] > p[y+1]: p[y], p[y+1] = p[y+1], p[y]; sgn = -sgn
            K = tuple(idx); out[K] = out.get(K, 0) + sgn * a * b
    return out
def iota(d, ij):
    i, j = ij; out = {}
    if d[i]: out[j] = out.get(j, 0) + d[i]
    if d[j]: out[i] = out.get(i, 0) - d[j]
    return out
def bracket(g, A, d, Bp):
    t1 = wedge3(iota(d, A), {Bp: 1}); t2 = wedge3(iota(g, Bp), {A: 1})
    out = {}
    for t in (t1, t2):
        for K, c in t.items(): out[K] = out.get(K, 0) + c
    return {K: c for K, c in out.items() if c}
