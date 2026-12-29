"""Companion to the proposed dimension-two completeness argument.

Python 3, SymPy 1.14. No data files, repository checkout or network needed.
Run with assertions enabled: python3 Codim4_checks.py

(1) Cover all rank-four character kernels by 13 named permutation orbits.
(2) Check the cubic coefficient identities at the exceptional q12=1 locus.
This does not verify earlier results of the paper or the geometric argument.
"""
from itertools import combinations, combinations_with_replacement, permutations
from math import prod
from sympy import Matrix, ZZ, cancel, factor, symbols
from sympy.matrices.normalforms import smith_normal_form

I = range(4)
pairs = list(combinations(I, 2))
def weight(source, target):
    return tuple(target.count(i) - source.count(i) for i in I)

weights = sorted({weight(ij, kl) for ij in pairs
                  for kl in combinations_with_replacement(I, 2)} - {(0,)*4})
assert len(weights) == 30

def characters(w):
    return [tuple(w[i] if l == j else -w[j] if l == i else 0
                  for i, j in pairs) for l in I if w[l] >= 0]

def smith(ws):
    C = Matrix([row for w in ws for row in characters(w)])
    entries = [abs(int(x)) for x in smith_normal_form(C, domain=ZZ).diagonal() if x]
    return len(entries), prod(entries)

# Entry (i,j,k) denotes u^i v^j xi^k for xi a primitive sixth root.
one, u, v = (0,0,0), (1,0,0), (0,1,0)
def mul(*args):
    i, j, k = map(sum, zip(*args))
    return i, j, k % 6
def power(a, n):
    return n*a[0], n*a[1], (n*a[2]) % 6
def inv(a):
    return power(a,-1)
def neg(a):
    return mul(a,(0,0,3))
def phase(a):
    return mul(a,(0,0,2))

U, V = inv(u), inv(v)
table = {
    'D1': (u,U,u,mul(v,power(u,-4)),mul(power(u,2),V),v),
    'D2': (u,mul(power(u,6),v),mul(power(u,-6),V),u,power(u,-3),v),
    'D3': (power(mul(u,v),2),mul(U,V),mul(u,v),mul(power(u,-5),power(v,-4)),u,v),
    'D4+': (U,mul(v,power(u,-2)),mul(u,V),one,u,v),
    'D5': (power(u,-2),mul(v,power(u,-3)),mul(power(u,3),V),u,power(u,3),v),
    'D6+': (v,u,U,mul(U,power(v,-2)),u,v),
    'D7': (U,v,V,u,u,v),
    'D8': (neg(one),mul(u,V),mul(U,v),U,u,v),
    'P': (one,mul(u,V),mul(U,v),U,u,v),
    'J': (one,u,U,u,U,v),
}
for label, source, cols, op in [('D4-', 'D4+', (0,1,3), neg),
                                ('D6-', 'D6+', (0,), neg),
                                ('D7*', 'D7', (0,3), phase)]:
    table[label] = tuple(op(x) if i in cols else x for i,x in enumerate(table[source]))

def permute(q,p):
    a = dict(zip(pairs,q))
    return tuple(a[p[i],p[j]] if p[i]<p[j] else inv(a[p[j],p[i]]) for i,j in pairs)

def canonical(q):
    # Use the lexicographically first unimodular pair of coordinates as the
    # new parameters, absorbing their root-of-unity factors as well.
    for (a,b,r),(c,d,s) in combinations(q,2):
        det = a*d-b*c
        if abs(det) == 1:
            result = []
            for i,j,k in q:
                m, n = (i*d-j*c)//det, (a*j-b*i)//det
                result.append((m,n,(k-m*r-n*s)%6))
            return tuple(result)
    raise AssertionError("Missing unimodular pair")

def support(q):
    def is_one(c):
        return mul(*(power(x,n) for x,n in zip(q,c))) == one
    return frozenset(w for w in weights if all(map(is_one,characters(w))))

def check_cover():
    expected = {'D1':12,'D2':24,'D3':24,'D4+':12,'D4-':12,'D5':24,
                'D6+':12,'D6-':12,'D7':4,'D7*':8,'D8':6,'P':6,'J':6}
    seen = {}
    for name in sorted(table):
        q = table[name]
        orbit = {canonical(permute(q,p)) for p in permutations(I)}
        assert len(orbit) == expected[name] and not set(seen).intersection(orbit)
        S = support(q)
        ranks = sorted(smith(t)[0] for t in combinations(S,2))
        assert smith(S)[0] == 4
        if name.startswith('D7'):
            assert len(S) == 3 and ranks == [4,4,4]
        elif name == 'D8':
            assert len(S) == 3 and ranks == [3,4,4]
        elif name == 'P':
            assert S == {(-1,-1,1,1),(1,1,-1,-1),(0,2,-1,-1),(2,0,-1,-1)}
        elif name == 'J':
            assert S == {(-1,1,0,0),(1,-1,0,0),(1,1,-1,-1),(0,2,-1,-1),(2,0,-1,-1)}
        else:
            assert len(S) == 2 and ranks == [4]
        if name not in ('J','P'):
            assert all(w.count(-1)==2 and smith([w])[0]==2 for w in S)
        for q0 in orbit:
            seen[q0] = support(q0)
        print(f"{name:4} {len(orbit):2} labelled cosets, support {sorted(S)}")
    assert len(seen) == 162
    # Any rank-four support contains a subset of at most three weights
    # increasing rank strictly at each step, since every singleton has rank >= 2.
    # Every pair/triple kernel of rank four must have exactly its Smith
    # torsion order many distinct two-dimensional components among our list.
    assert {smith([w])[0] for w in weights} == {2,3}
    tests = 0
    for m in [2,3]:
        for ws in combinations(weights,m):
            rank, order = smith(ws)
            if rank == 4:
                covered = sum(S.issuperset(ws) for S in seen.values())
                assert covered == order, (ws, covered, order)
                tests += 1
    print("Rank-four subsets of size 2 or 3 checked:", tests)
    print("All 162 cosets accounted for, in 13 disjoint orbits.")

def check_overlaps():
    # Ordered words x<y<z<w. Hold yyx and yxx as temporary symbols since
    # reducing one in terms of the other gives a two-equation linear system.
    p,A,B,D,E,H,K,nu,a,b,c,d,r,s = symbols('p A B D E H K nu a b c d r s')
    rules = {'yx': {'xy':p, 'xx':r, 'yy':s, 'zw':a},
             'zx': {'xz':A}, 'zy': {'yz':B},
             'wx': {'xw':D, 'yw':H}, 'wy': {'xw':K, 'yw':E},
             'wz': {'zw':nu, 'xx':c, 'xy':d, 'yy':b}}
    def coeff(word, target, first=None):
        if first is None and word in ('yyx','yxx'):
            return int(word==target)
        for i in ([first] if first is not None else range(len(word)-1)):
            pair = word[i:i+2]
            if pair in rules:
                return sum(val*coeff(word[:i]+term+word[i+2:], target)
                           for term,val in rules[pair].items())
        return int(word==target)
    def diff(word, target):
        return coeff(word,target,0)-coeff(word,target,1)
    for target, expected in [('zzw',a*(A*B*nu-1)),('xyz',a*d*A**2*B**2),
                             ('xxz',A*(B-A)*r+a*c*A**3*B),
                             ('yyz',B*(A-B)*s+a*b*A*B**3)]:
        assert factor(diff('zyx',target)-expected)==0
    # On a component where a is not identically zero we have d=0.
    rules['wz']['xy'] = 0
    sub = {r:a*c*A**2*B/(A-B), s:a*b*A*B**2/(B-A)}
    centre = {a:0,b:0,c:0,p:1,nu:1/(A*B),D:1/A,E:1/B,K:0,H:0}
    eq = {}
    for target in ['yzw','yyy']:
        f, g = coeff('yyx',target,1), coeff('yxx',target,0)
        assert coeff('yyx','yxx',1)==r and coeff('yxx','yyx',0)==s
        assert coeff('yyx','yyx',1)==0 and coeff('yxx','yxx',0)==0
        F = (f+r*g)/(1-r*s)
        G = g+s*F
        if target=='yzw':
            assert cancel(F-a*(1+p*B*E+r*B*H)/(1-r*s))==0
            assert cancel(G-(s*F+a*B*H))==0
        else:
            assert cancel(F-(p+1)*s/(1-r*s))==0 and cancel(G-s*F)==0
        resid = diff('wzx',target)+diff('wzx','yyx')*F+diff('wzx','yxx')*G
        first = nu*(B-A)*H if target=='yzw' else -A*H*b
        assert cancel(resid-(first+b*F-A*H*c*G))==0
        eq[target] = cancel(resid.subs(sub))
    U0 = cancel((eq['yzw']-eq['yzw'].subs(H,0))/H)
    C0 = cancel(eq['yzw'].subs(H,0)/(a*b))
    assert cancel(eq['yzw']-U0*H-a*b*C0)==0
    assert factor(U0.subs(centre))==factor((B-A)/(A*B))
    assert cancel(C0.subs(centre)-2)==0
    h = symbols('h')
    residual = cancel(eq['yyy'].subs(H,a*b*h)/(a*b**2))
    for f0 in (U0, C0, residual):
        assert factor(f0.as_numer_denom()[1].subs(centre)) != 0
    value = factor(residual.subs(centre).subs(h,-2*A*B/(B-A)))
    assert cancel(value-2*A*B*(A+B)/(B-A))==0
    print('Coefficient after factoring a*b^2 at the quantum point:',value)
    print('Cubic overlap identities verified.')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so assertions are enabled.')
    check_cover()
    check_overlaps()
