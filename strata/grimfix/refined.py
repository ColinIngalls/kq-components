"""Refined stratification, so that the conjecture can be decided at EVERY Q, not only at generic points of strata.
A point Q determines S2 = its HH^2 support and S3 = the set of HH^3 target weights w = g + d (g, d in S2, K^3_w != 0)
that are in C_Q.  Refined strata = components of the character loci, found by the same search as strata.py (add one
weight at a time: an HH^2 weight, or a target weight of the current S2).  Writes refined.json."""
import itertools, json, sys
src = open('../strata.py').read().split('# BFS over branches')[0]
S = {}; exec(src, S)
G = S['G']; CH = S['CH']; components = S['components']; char_on = S['char_on']; canon = S['canon']; chars = S['chars']
def basis3(w): return [a for a in itertools.product([0, 1], repeat=4) if sum(a) == 3 and all(a[i] + w[i] >= 0 for i in range(4))]
def targets(S2):
    out = set()
    for g, d in itertools.combinations_with_replacement(sorted(S2), 2):
        w = tuple(x+y for x, y in zip(g, d))
        if any(w) and min(w) >= -1 and basis3(w): out.add(w)
    return out
CH3 = {}
def ch(w):
    if w not in CH3: CH3[w] = chars(w)
    return CH3[w]
def trivial(c, comp):
    return char_on(c, comp) == (0, tuple([0]*len(comp[2][0])))
def live2(comp): return frozenset(g for g in G if any(g) and all(trivial(c, comp) for c in CH[g]))
def live3(comp, S2): return frozenset(w for w in targets(S2) if all(trivial(c, comp) for c in ch(w)))
def lat(Ws): return [c for w in Ws for c in ch(w)]
seen = {}; queue = []
d0, comps = components([]); c0 = comps[0]; s2 = live2(c0); s3 = live3(c0, s2)
seen[canon(c0, s2 | s3)] = (s2, s3, c0, d0); queue.append((s2, s3))
while queue:
    s2, s3 = queue.pop()
    cand = [g for g in G if any(g) and g not in s2] + [w for w in targets(s2) if w not in s3]
    for x in cand:
        d, cs = components(lat(s2 | s3 | {x}))
        for c in cs:
            t2 = live2(c); t3 = live3(c, t2)
            k = canon(c, t2 | t3)
            if k not in seen: seen[k] = (t2, t3, c, d); queue.append((t2, t3))
out = []
for k, (s2, s3, c, d) in seen.items():
    N, rho, E = c
    out.append({"live": [list(g) for g in sorted(s2)] + [[0, 0, 0, 0]], "targets": sorted(map(list, s3)), "dim": d,
                "codim": 6 - d, "N": N, "rho": rho, "E": E})
json.dump(out, open('refined.json', 'w'))
from collections import Counter
print("refined strata:", len(out), " distinct HH2 supports:", len({tuple(map(tuple, b['live'])) for b in out}))
print("by codim:", sorted(Counter(b['codim'] for b in out).items()))
