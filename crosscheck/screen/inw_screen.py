"""inw_screen.py (Item B): diagonal 1-PS screen on the ROW SPACE of each maximal family's generic relations.
For w in Z^4 (box), in_w(R) = span of the lowest-w-weight parts of a w-adapted echelon basis of R (exact over QQ, parameters
at random rational values).  in_w(R) is a K_Q iff it is spanned by 6 binomials x_j x_i - q x_i x_j over the 6 pairs.
Q-locus dimension: rank of dQ/dparams via dual numbers (exact).
Caveats: z (root of unity) and K1.1 (algebraic constant) are replaced by random rationals -> structural screen only;
eta-blocks (repeated eigenvalues) are flagged: there the eta-eigenbasis is not unique and diagonal limits are not exhaustive."""
import json, re, csv, itertools, random, sys
from fractions import Fraction as Fr

class D:
    """dual number a + b eps over QQ"""
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a = Fr(a); s.b = Fr(b)
    def _c(o): return o if isinstance(o, D) else D(o)
    def __add__(s, o): o = D._c(o); return D(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return D(-s.a, -s.b)
    def __sub__(s, o): return s + (-D._c(o))
    def __rsub__(s, o): return D._c(o) - s
    def __mul__(s, o): o = D._c(o); return D(s.a * o.a, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def inv(s):
        if s.a == 0: raise ZeroDivisionError
        return D(1 / s.a, -s.b / s.a ** 2)
    def __truediv__(s, o): return s * D._c(o).inv()
    def __rtruediv__(s, o): return D._c(o) * s.inv()
    def __pow__(s, n):
        if n < 0: return (s ** (-n)).inv()
        r = D(1)
        for _ in range(n): r = r * s
        return r
    def iszero(s): return s.a == 0 and s.b == 0

fams = json.load(open('../data/fams.json'))
meta = {r['label']: r for r in csv.DictReader(open('../data/maximal_families.csv'))}

def blocks(head):
    N = int(re.search(r'N=(\d+)', head).group(1)); e = list(map(int, re.search(r'e=\(([^)]*)\)', head).group(1).split(',')))
    mP = re.search(r'P=(\[\[.*?\]\]|\[\])', head); P = json.loads(mP.group(1)) if mP else []
    cols = [(e[i] % N, tuple(p[i] for p in P)) for i in range(4)]
    return [[i + 1 for i in range(4) if cols[i] == c] for c in sorted(set(cols)) if sum(1 for x in cols if x == c) > 1]

WORDRE = re.compile(r'(x\d\^2|x\d\*x\d)$')
def rel_terms(r):
    # split at top-level ' + ' / ' - ' (already '+ -' in the file), return [(coef_str, (a,b))]
    out, depth, buf, i = [], 0, '', 0
    s = r
    parts = []
    while i < len(s):
        c = s[i]
        if c == '(': depth += 1
        if c == ')': depth -= 1
        if depth == 0 and s.startswith(' + ', i): parts.append(buf); buf = ''; i += 3; continue
        if depth == 0 and s.startswith(' - ', i): parts.append(buf); buf = '-'; i += 3; continue
        buf += c; i += 1
    parts.append(buf)
    for t in parts:
        t = t.strip(); m = WORDRE.search(t)
        w = m.group(1)
        word = (int(w[1]), int(w[1])) if '^' in w else (int(w[1]), int(w[4]))
        c = t[:m.start()].rstrip('*').strip()
        if c in ('', '+'): c = '1'
        if c == '-': c = '-1'
        out.append((c, word))
    return out

def to_py(c):
    c = c.replace('^', '**').replace('K1.1', 'K11')
    c = re.sub(r'\$\.(\d+)', r'P[\1]', c)
    c = re.sub(r'(?<![A-Za-z_\d.])(\d+)(?![\d.])', r'Fr(\1)', c)   # integer literals exact
    c = c.replace('**Fr(', '**int(')
    return c

def matrix_at(F, vals):
    rows = []
    for r in F['rels']:
        row = [D(0)] * 16
        for c, (a, b) in rel_terms(r):
            v = eval(to_py(c), {'Fr': Fr, 'int': int}, vals)
            if not isinstance(v, D): v = D(v)
            row[(a - 1) * 4 + (b - 1)] = row[(a - 1) * 4 + (b - 1)] + v
        rows.append(row)
    return rows

def inw(rows, w):
    """lowest-weight initial subspace; returns list of initial forms (dicts col->D) or None if a pivot is not invertible"""
    wt = [w[k // 4] + w[k % 4] for k in range(16)]
    order = sorted(range(16), key=lambda k: (wt[k], k))
    M = [r[:] for r in rows]; piv = []; R = 0
    for col in order:
        p = next((i for i in range(R, len(M)) if M[i][col].a != 0), None)
        if p is None: continue
        M[R], M[p] = M[p], M[R]
        pv = M[R][col]
        M[R] = [x / pv for x in M[R]]
        for i in range(len(M)):
            if i != R and not M[i][col].iszero():
                f = M[i][col]; M[i] = [x - f * y for x, y in zip(M[i], M[R])]
        piv.append(col); R += 1
        if R == len(M): break
    if R < 6: return None
    forms = []
    for i in range(6):
        c0 = wt[piv[i]]
        forms.append({k: M[i][k] for k in range(16) if wt[k] == c0 and M[i][k].a != 0})
    return forms

def kq_of(forms):
    """if the initial forms span a K_Q: return q dict (i,j)->D with x_j x_i = q x_i x_j, else None"""
    # the span must decompose by pairs: every form supported on one pair {x_i x_j, x_j x_i}
    q = {}
    for f in forms:
        ks = sorted(f)
        pairs = {frozenset(divmod(k, 4)) for k in ks}
        if len(pairs) != 1 or len(ks) != 2: return None
        (k1, k2) = ks; a, b = divmod(k1, 4)
        if a == b: return None
        i, j = min(a, b), max(a, b)
        cij, cji = f[i * 4 + j], f[j * 4 + i]       # cij x_i x_j + cji x_j x_i = 0 -> x_j x_i = -cij/cji x_i x_j
        if cij.a == 0 or cji.a == 0: return None
        if (i + 1, j + 1) in q: return None
        q[(i + 1, j + 1)] = -cij / cji
    return q if len(q) == 6 else None

random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
rnd = lambda: Fr(random.choice([x for x in range(-40, 41) if x]), random.randint(1, 17))
BOX = [w for w in itertools.product(range(-3, 4), repeat=3)]
out = {}
labels = sys.argv[2:] if len(sys.argv) > 2 else [F['label'] for F in fams]
for F in fams:
    if F['label'] not in labels: continue
    txt = ' '.join(F['rels'])
    params = sorted(set(re.findall(r'\$\.(\d+)', txt)), key=int)
    svars = sorted(set(re.findall(r'\bs\d+\b', txt)))
    base = {('P'): {}}
    pv = {int(k): rnd() for k in params}; sv = {s: rnd() for s in svars}
    const = {'z': D(rnd()), 'K11': D(rnd())}
    names = [('P', k) for k in params] + [('s', s) for s in svars]
    found = {}
    try:
        rows0 = matrix_at(F, dict(P={int(k): D(pv[int(k)]) for k in params}, **{s: D(sv[s]) for s in svars}, **const))
    except ZeroDivisionError:
        out[F['label']] = 'EVALFAIL'; continue
    for w3 in BOX:
        w = (0,) + w3
        fo = inw(rows0, w)
        if fo is None: continue
        q = kq_of(fo)
        if q is None: continue
        found[w] = q
    if not found:
        out[F['label']] = {'kq': False}
        print(F['label'], 'stratum', F['stratum'], 'blocks', blocks(F['head']), 'fam_dim', meta[F['label']]['family_dim'], ': no diagonal K_Q limit (parameters fixed)')
        continue
    # dimension of the Q-locus for each distinct K_Q limit (up to which w): rank of the Jacobian, columns = parameters
    ranks = {}
    for w, q in found.items():
        cols = []
        for nm in names:
            vals = dict(P={int(k): D(pv[int(k)], 1 if nm == ('P', k) else 0) for k in params},
                        **{s: D(sv[s], 1 if nm == ('s', s) else 0) for s in svars}, **const)
            fo = inw(matrix_at(F, vals), w); qq = kq_of(fo)
            cols.append([qq[k].b / qq[k].a for k in sorted(qq)])    # d log q
        # rank over QQ
        Mx = [list(r) for r in zip(*cols)] if cols else []
        rk = 0
        Mx = [r[:] for r in Mx]
        ncol = len(cols)
        for c in range(ncol):
            p = next((i for i in range(rk, len(Mx)) if Mx[i][c] != 0), None)
            if p is None: continue
            Mx[rk], Mx[p] = Mx[p], Mx[rk]
            for i in range(len(Mx)):
                if i != rk and Mx[i][c] != 0:
                    f = Mx[i][c] / Mx[rk][c]; Mx[i] = [x - f * y for x, y in zip(Mx[i], Mx[rk])]
            rk += 1
        ranks[w] = rk
    best = max(ranks.values())
    out[F['label']] = {'kq': True, 'max_qdim': best, 'n_w': len(found)}
    print(F['label'], 'stratum', F['stratum'], 'blocks', blocks(F['head']), 'fam_dim', meta[F['label']]['family_dim'],
          ': diagonal K_Q limit for', len(found), 'weights w; max q-locus dim', best, ' e.g. w =', max(ranks, key=ranks.get))
json.dump(out, open('inw_screen_%s.json' % (sys.argv[1] if len(sys.argv) > 1 else '5'), 'w'), indent=1)
