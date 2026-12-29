#!/usr/bin/env python3
"""Table 8 of the paper against branches.json (standard library only; imports strata.py).
(1) the codimension-4 strata are 162 cosets forming 13 S4-orbits, one for each representative of Table 8 / Table 9,
    with the printed sizes and supports;
(2) the column "components through R_Q" for the eleven cosets of Table 9, recomputed from the rule of Thm 7.1.2: the
    subsets J of the support (no opposite pair) with E_J maximal, i.e. no larger J has the same dim B_J.
usage: python3 table8.py"""
import io, contextlib, itertools, json
with contextlib.redirect_stdout(io.StringIO()):
    import strata as S

# a coordinate q = root^k u^a v^b with root a primitive sixth root of 1, written (a, b, k)
def m(a=0, b=0, k=0): return (a, b, k)
NEG, Z3 = 3, 2                                                  # -1 and zeta (zeta^3 = 1) as sixth roots
def coset(q): return (6, [x[2] % 6 for x in q], [[x[0], x[1]] for x in q])
U, Ui, V, Vi, one = m(1), m(-1), m(0, 1), m(0, -1), m()
def times(x, k): return (x[0], x[1], x[2] + k)
D1 = [U, Ui, U, m(-4, 1), m(2, -1), V]
D2 = [U, m(6, 1), m(-6, -1), U, m(-3), V]
D3 = [m(2, 2), m(-1, -1), m(1, 1), m(-5, -4), U, V]
D4 = [Ui, m(-2, 1), m(1, -1), one, U, V]
D5 = [m(-2), m(-3, 1), m(3, -1), U, m(3), V]
D6 = [V, U, Ui, m(-1, -2), U, V]
D7 = [Ui, V, Vi, U, U, V]
D8 = [m(k=NEG), m(1, -1), m(-1, 1), Ui, U, V]
Bp = [one, U, Ui, V, Vi, m(-1, -1)]                             # B'  : (1, a, 1/a, b, 1/b, 1/(ab))
Bpp = [one, U, Ui, U, Ui, V]                                    # B'' : (1, a, 1/a, a, 1/a, v)
a, b, c, d = (2,-1,-1,0), (2,0,-1,-1), (1,-1,-1,1), (-1,1,-1,1)
pm = lambda g: [g, tuple(-x for x in g)]
# name: (representative, orbit size, support, components column: (F1, F2, F3-) branch counts)
TABLE = {
 'D1':  (D1, 12, [a, b], (2,0,0)),
 'D2':  (D2, 24, [(-1,2,-1,0), b], (2,0,0)),
 'D3':  (D3, 24, [c, b], (1,1,0)),
 'D4+': (D4, 12, [d, (1,1,-1,-1)], (0,2,0)),
 'D4-': ([times(x, NEG) if i in (0,1,3) else x for i, x in enumerate(D4)], 12, [d, (1,1,-1,-1)], (0,2,0)),
 'D5':  (D5, 24, [d, b], (1,1,0)),
 'D6+': (D6, 12, [(-1,-1,0,2), b], (2,0,0)),
 'D6-': ([times(x, NEG) if i == 0 else x for i, x in enumerate(D6)], 12, [(-1,-1,0,2), b], (2,0,0)),
 'D7':  (D7, 4, [(-1,0,-1,2), (-1,0,2,-1), b], (3,0,0)),
 'D7z': ([times(x, Z3) if i in (0,3) else x for i, x in enumerate(D7)], 8, [(-1,0,-1,2), (-1,0,2,-1), b], (3,0,0)),
 'D8':  (D8, 6, [(-1,-1,1,1), (0,2,-1,-1), b], (2,1,1)),
 "B'":  (Bp, 6, pm((-1,-1,1,1)) + [(0,2,-1,-1), b], None),
 "B''": (Bpp, 6, pm((1,-1,0,0)) + [(1,1,-1,-1), (0,2,-1,-1), b], None),
}
PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def permuted(comp, p):
    N, rho, E = comp; rho2, E2 = [0]*6, [None]*6
    for k, (i, j) in enumerate(PAIRS):
        x, y = p[i], p[j]; s = 1 if x < y else -1; t = PAIRS.index((min(x, y), max(x, y)))
        rho2[t] = s*rho[k] % N; E2[t] = [s*e for e in E[k]]
    return (N, rho2, E2)
def key(comp): return S.canon(comp, S.live(comp))[1:]           # the coset itself: characters and their values

B = json.load(open('branches.json'))
strata = {key((r['N'], r['rho'], r['E'])): frozenset(map(tuple, r['live'])) - {(0,0,0,0)} for r in B if r['codim'] == 4}
ok = len(strata) == 162
seen = set()
for name, (q, size, supp, col) in TABLE.items():
    comp = coset(q)
    orbit = {key(permuted(comp, p)) for p in itertools.permutations(range(4))}
    live = S.live(comp) - {(0,0,0,0)}
    good = len(orbit) == size and orbit <= set(strata) and not orbit & seen and live == frozenset(supp) \
        and strata.get(key(comp)) == live
    seen |= orbit
    note = ""
    if col is not None:
        adm = [J for n in range(len(supp)+1) for J in itertools.combinations(supp, n)
               if not any(tuple(-x for x in g) in J for g in J)]
        dim = {J: S.components(S.lat(J))[0] for J in adm}
        maxi = [J for J in adm if not any(set(J) < set(K) and dim[K] == dim[J] for K in adm)]
        f1 = sum(1 for J in maxi if len(J) == 1 and 2 in J[0]); f2 = sum(1 for J in maxi if len(J) == 1 and 2 not in J[0])
        sub = [J for J in maxi if 2 <= len(J) < len(supp)]
        f3 = sum(1 for J in sub if len(J) == 2 and dim[J] == 3 and all(2 in g for g in J))
        col_ok = (f1, f2, f3) == col and () in maxi and tuple(supp) in maxi and len(sub) == f3
        good = good and col_ok
        note = "  branches: Q, F1 x%d, F2 x%d, F3- x%d, D" % (f1, f2, f3)
    ok = ok and good
    print("%-4s orbit %2d  %s%s" % (name, len(orbit), "ok" if good else "MISMATCH", note))
ok = ok and seen == set(strata)
print("TABLE8 strata of codimension 4: %d, covered %d, orbits %d, sizes %s: %s"
      % (len(strata), len(seen), len(TABLE), [t[1] for t in TABLE.values()], "ALL OK" if ok else "FAILED"))
