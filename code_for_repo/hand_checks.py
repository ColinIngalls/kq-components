#!/usr/bin/env python3
"""Checks of the computations done by hand in the paper (SymPy only, exact).
  A. Prop. 7.5.1: the one-parameter subgroups h and their eigenspaces; R cap (U x U) for F3- and D8; the operator
     sigma of D7 and the map x1 <-> x3 between the two twisted cosets.
  B. The display after Lemma 7.3.3 (bracket of the Jordan classes), from the logarithmic bracket of Thm 5.3.2.
  C. Lemma 7.4.4, case yx = xy + x^2.
  D. Lemma 7.4.5, the last step (the coefficient of z w^2 in w(yx) = (wy)x).
Each line printed ends in ok or FAILED; the last line is HANDCHECKS ... ALL OK.   usage: python3 hand_checks.py"""
import itertools
import sympy as sp

results = []
def report(name, good):
    results.append(bool(good))
    print("%-78s %s" % (name, "ok" if good else "FAILED"))

# ---------- A. Prop. 7.5.1 ----------
a, b, c, d = (2,-1,-1,0), (2,0,-1,-1), (1,-1,-1,1), (-1,1,-1,1)
FAM = {  # family: (weights of the added first-order terms, h, eigenspace dimensions)
  'F3-': ([(0,-1,-1,2), a],                      (0,1,-1,0),  (2,1,1)),
  'D1':  ([a, b],                                (0,1,-1,1),  (2,1,1)),
  'D2':  ([(-1,2,-1,0), b],                      (0,1,2,-2),  (1,1,1,1)),
  'D3':  ([c, b],                                (0,2,-1,1),  (1,1,1,1)),
  'D6':  ([(-1,-1,0,2), b],                      (0,2,-1,1),  (1,1,1,1)),
  'D4':  ([d, (1,1,-1,-1)],                      (0,1,1,0),   (2,2)),
  'D5':  ([d, b],                                (0,-2,-1,1), (1,1,1,1)),
  'D7':  ([(-1,0,-1,2), (-1,0,2,-1), b],         (0,1,0,0),   (3,1)),
  'D8':  ([(-1,-1,1,1), (0,2,-1,-1), b],         (0,0,-1,1),  (2,1,1))}
for name, (W, h, dims) in FAM.items():
    good = (sp.Matrix(W).rank() == 2 and all(sum(x*y for x, y in zip(g, h)) == 0 for g in W)
            and tuple(sorted((h.count(v) for v in set(h)), reverse=True)) == dims)
    report("7.5.1 %-4s h = %s fixes every weight, eigenspaces %s" % (name, h, dims), good)

u, v, t1, t2, t3, z = sp.symbols('u v t1 t2 t3 zeta')
WORDS = [(i, j) for i in range(1, 5) for j in range(1, 5)]
def rank_R_plus_UU(rels, U):
    rows = [[r.get(w, 0) for w in WORDS] for r in rels]
    rows += [[1 if w == (i, j) else 0 for w in WORDS] for i in U for j in U]
    return sp.Matrix(rows).rank(simplify=True)

m, n = t1*t2/(2*v), t1*t3/(2*v); r = m*n
D8 = [  # Remark 7.7.4, each relation as lhs - rhs
  {(2,1): 1, (1,2): 1, (3,4): -t1},
  {(3,1): 1, (1,3): -u/(v*(1-r)), (2,3): m/(u*(1-r))},
  {(4,1): 1, (1,4): -v/u, (2,4): -v*m/u},
  {(3,2): 1, (2,3): -1/(u*(1-r)), (1,3): u*n/(v*(1-r))},
  {(4,2): 1, (2,4): -u, (1,4): -u*n},
  {(4,3): 1, (3,4): -v*(1+r), (2,2): -t2, (1,1): -t3}]
report("7.5.1 D8: R cap (U x U) = 0 for U = <x1,x2> (general member)", rank_R_plus_UU(D8, (1, 2)) == 6 + 4)
q23, t, s = sp.symbols('q23 t s'); q12, q24 = sp.symbols('q12 q24')
F3 = [{(2,1): 1, (1,2): -q12}, {(3,1): 1, (1,3): -1/q12}, {(4,1): 1, (1,4): 1},
      {(3,2): 1, (2,3): -q23, (4,4): -t, (1,1): -s}, {(4,2): 1, (2,4): -q24}, {(4,3): 1, (3,4): -1/q24}]
report("7.5.1 F3-: R cap (U x U) != 0 for U = <x1,x4> (it contains x4x1 + x1x4)", rank_R_plus_UU(F3, (1, 4)) < 6 + 4)

def D7(u, v, t1, t2, t3, zc):
    """relations of D7 over the coset of zc: leading word -> right hand side; q12 = zc/u, q23 = zc u"""
    return {(2,1): {(1,2): zc/u}, (3,1): {(1,3): v, (4,4): t1}, (4,1): {(1,4): 1/v, (3,3): t2},
            (3,2): {(2,3): zc*u}, (4,2): {(2,4): u}, (4,3): {(3,4): v, (1,1): t3}}
def zero_mod_zeta(e):
    num = sp.numer(sp.together(e))
    return sp.rem(sp.expand(num), z**2 + z + 1, z) == 0
for name, zc in (('1', sp.Integer(1)), ('zeta', z)):
    R = D7(u, v, t1, t2, t3, zc)
    # x2 w = sigma(w) x2 for w = x1, x3, x4
    s1 = R[(2,1)][(1,2)]; s3 = 1/R[(3,2)][(2,3)]; s4 = 1/R[(4,2)][(2,4)]
    want = (zc/u, 1/(zc*u), 1/u)
    report("7.5.1 D7, zeta = %s: sigma = u^-1 diag(zeta, zeta^-1, 1)" % name,
           all(zero_mod_zeta(x - y) for x, y in zip((s1, s3, s4), want)))
swap = {1: 3, 3: 1, 2: 2, 4: 4}
for zc, zi, name in ((z, z**2, "zeta -> zeta^-1"), (z**2, z, "zeta^-1 -> zeta")):
    S, T = D7(u, v, t1, t2, t3, zc), D7(u, 1/v, -t1/v, t3, t2, zi)
    good = True
    for lead, rhs in S.items():
        rel = {lead: sp.Integer(1)}
        for w, cf in rhs.items(): rel[w] = rel.get(w, 0) - cf
        out = {}
        for (i, j), cf in rel.items():          # apply x1 <-> x3, then reduce by the target relations
            w = (swap[i], swap[j])
            for w2, c2 in (T[w].items() if w in T else [(w, 1)]):
                out[w2] = out.get(w2, 0) + cf*c2
        good = good and all(zero_mod_zeta(x) for x in out.values())
    report("7.5.1 D7: x1 <-> x3 maps (u,v,t1,t2,t3) to (u,1/v,-t1/v,t3,t2), %s" % name, good)

# ---------- B. display after Lemma 7.3.3 ----------
def wedge(idx):
    """(sign, sorted tuple) of E_idx, sign 0 if an index repeats"""
    if len(set(idx)) < len(idx): return 0, ()
    inv = sum(1 for i, j in itertools.combinations(idx, 2) if i > j)
    return (-1)**inv, tuple(sorted(idx))
def half(delta, I, J):
    """iota_delta E_I wedge E_J, for |I| = 2"""
    i, j = I
    out = {}
    for coef, rest in ((delta[i-1], (j,)), (-delta[j-1], (i,))):
        sg, K = wedge(rest + J)
        if sg and coef: out[K] = out.get(K, 0) + sg*coef
    return out
def logbracket(g, I, dlt, J):
    out = half(dlt, I, J)
    for K, cf in half(g, J, I).items(): out[K] = out.get(K, 0) + cf
    return out
g = (1,0,0,-1); mg = (-1,0,0,1)
A = sp.symbols('a1:4'); Bc = sp.symbols('b1:4')
total = {}
for ai, I in zip(A, [(1,4), (2,4), (3,4)]):
    for bj, J in zip(Bc, [(1,4), (1,2), (1,3)]):
        for K, cf in logbracket(g, I, mg, J).items():
            total[K] = sp.expand(total.get(K, 0) + ai*bj*cf)
a1, a2, a3 = A; b1, b2, b3 = Bc
shown = {(1,2,4): 2*(a2*b1 - a1*b2), (1,3,4): 2*(a3*b1 - a1*b3),
         (1,2,3): a2*b3 - a3*b2, (2,3,4): -(a2*b3 - a3*b2)}
report("display after 7.3.3: {a, b} = 2(a2b1-a1b2)E124 + 2(a3b1-a1b3)E134 + (a2b3-a3b2)(E123-E234)",
       all(sp.expand(total.get(K, 0) - shown.get(K, 0)) == 0 for K in set(total) | set(shown)))

# ---------- noncommutative normal forms ----------
def normal(poly, rules):
    """poly: word (string) -> coefficient; rules: two-letter word -> poly"""
    todo, done = list(poly.items()), {}
    while todo:
        w, cf = todo.pop()
        for i in range(len(w) - 1):
            if w[i:i+2] in rules:
                todo += [(w[:i] + w2 + w[i+2:], cf*c2) for w2, c2 in rules[w[i:i+2]].items()]
                break
        else:
            done[w] = done.get(w, 0) + cf
    return {w: cf for w, cf in ((w, sp.cancel(cf)) for w, cf in done.items()) if cf != 0}
def add(*terms):
    out = {}
    for k, p in terms:
        for w, cf in p.items(): out[w] = out.get(w, 0) + k*cf
    return out
def mul(p, q):
    out = {}
    for (w1, c1), (w2, c2) in itertools.product(p.items(), q.items()):
        out[w1 + w2] = out.get(w1 + w2, 0) + c1*c2
    return out
def same(p, q, rules): return not normal(add((1, p), (-1, q)), rules)

# ---------- C. Lemma 7.4.4, the case yx = xy + x^2 ----------
J = {'yx': {'xy': 1, 'xx': 1}}
X, Y = {'x': 1}, {'y': 1}
al, be, ga, de = sp.symbols('al be ga de')
Lx, Ly = {'x': al, 'y': be}, {'x': ga, 'y': de}
obstruction = normal(add((1, mul(Ly, Lx)), (-1, mul(Lx, Ly)), (-1, mul(Lx, Lx))), J)
# proportional to yx - xy - x^2 means: normal form zero
sols = sp.solve(list(obstruction.values()), [be, de], dict=True)
report("7.4.4: the automorphisms are x -> l x, y -> l(y + l' x)", sols == [{be: 0, de: al}])
report("7.4.4: [xy, x] = x^3", same(add((1, {'xyx': 1}), (-1, {'xxy': 1})), {'xxx': 1}, J))
report("7.4.4: [y^2, x] = 2x^2y + 2x^3", same(add((1, {'yyx': 1}), (-1, {'xyy': 1})), {'xxy': 2, 'xxx': 2}, J))
report("7.4.4: x^2 y = (y - 2x) x^2", same({'xxy': 1}, {'yxx': 1, 'xxx': -2}, J))
cc, dd, bb, k = sp.symbols('c d b k')          # k = l n
F = {'xx': cc, 'xy': dd, 'yy': bb}
eq = list(normal(add((1, mul(F, X)), (-k, mul(X, F))), J).values())
sF = sp.solve(eq, [cc, dd, bb, k], dict=True)
report("7.4.4: F x = ln x F with F != 0 forces ln = 1 and F = c x^2",
       all((S.get(cc, cc) == 0 and S.get(dd, dd) == 0 and S.get(bb, bb) == 0) or
           (S.get(k) == 1 and S.get(dd) == 0 and S.get(bb) == 0) for S in sF) and
       any(S.get(k) == 1 and cc not in S for S in sF))
l, lp, np_, eps = sp.symbols("l lp np eps")
nn = 1/l
NLy = {'y': nn*l, 'x': nn*l*(lp + np_)}        # N(L(y)) = l n (y + (l' + n') x)
FF = {'xx': 1}
eq = list(normal(add((1, mul(FF, Y)), (-1, mul(NLy, FF))), J).values())
report("7.4.4: F y = (NL)(y) F with F = x^2 gives l' + n' = -2", sp.solve(eq, [np_], dict=True) == [{np_: -2 - lp}])
lam = 1 + eps
# y = Y + x/eps: in the letters x, Y the relation yx = lam xy reads as follows
rel = add((1, mul({'Y': 1, 'x': 1/eps}, X)), (-lam, mul(X, {'Y': 1, 'x': 1/eps})))
rel = {w: sp.cancel(cf) for w, cf in rel.items()}
report("7.4.4: substituting y = Y + x/eps gives Yx = lam xY + x^2",
       rel.get('Yx') == 1 and sp.cancel(rel.get('xY') + lam) == 0 and sp.cancel(rel.get('xx') + 1) == 0)
def image_of_Y(mx, my):
    """diag(mx, my) in x, y, applied to Y = y - x/eps, written in x, Y"""
    cy = my; cx = my/eps - mx/eps
    return sp.cancel(cy), sp.cancel(cx)
cy, cx = image_of_Y(l, l*(1 + eps*lp))
report("7.4.4: L_eps(Y) = l(1 + eps l')Y + l l' x", sp.cancel(cy - l*(1 + eps*lp)) == 0 and sp.cancel(cx - l*lp) == 0)
ne = lam**-2/l/(1 + eps*lp)
cy, cx = image_of_Y(nn, ne)
report("7.4.4: N_eps(Y) = n_eps Y + (n_eps - n)/eps x", sp.cancel(cy - ne) == 0 and sp.cancel(cx - (ne - nn)/eps) == 0)
report("7.4.4: N_eps L_eps = diag(1, lam^-2)", sp.cancel(nn*l - 1) == 0 and sp.cancel(ne*l*(1 + eps*lp) - lam**-2) == 0)
report("7.4.4: (n_eps - n)/eps -> -n(2 + l') = n n'",
       sp.simplify(sp.limit((ne - nn)/eps, eps, 0) - nn*(-2 - lp)) == 0)

# ---------- D. Lemma 7.4.5, last step ----------
kap, nu, aa, Aa, Bb, dl, rho = sp.symbols('kappa nu a A B delta rho')
R = {'yx': {'xy': kap, 'zw': aa}, 'wz': {'zw': nu}, 'zx': {'xz': Aa}, 'zy': {'yz': Bb},
     'wx': {'xw': dl}, 'wy': {'yw': rho}}
left = normal(mul({'w': 1}, R['yx']), R)        # w(yx)
right = normal(mul(R['wy'], X), R)              # (wy)x
diff = add((1, left), (-1, right))
diff = {w: sp.factor(cf) for w, cf in diff.items() if sp.expand(cf) != 0}
report("7.4.5: w(yx) - (wy)x = a(nu - delta rho) z w^2",
       set(diff) == {'zww'} and sp.expand(diff['zww'] - aa*(nu - dl*rho)) == 0)

print("HANDCHECKS %d of %d: %s" % (sum(results), len(results), "ALL OK" if all(results) else "FAILED"))
raise SystemExit(0 if all(results) else 1)
