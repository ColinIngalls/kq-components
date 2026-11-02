#!/usr/bin/env python3
"""CSV tables for the results note: pairs at the generic points of their generated strata (Task 1 + naive flatness +
formula (b)); T6-type cases (unobstructed at order 2, naive family not flat) with the substrata where they obstruct."""
import json, glob, re, csv, io, contextlib, itertools
with contextlib.redirect_stdout(io.StringIO()):
    import strata as S
    import bracket_b as BB
G = S.G; GI = {g: i+1 for i, g in enumerate(G)}
B = json.load(open('branches.json')); P = json.load(open('pairs.json'))
PB = BB.PB
FL = {}
for f in glob.glob('logs/fl_*.log'):
    for l in open(f):
        m = re.match(r'FLAT2 br=(\d+) g=(\[.*?\]) d=(\[.*?\]) combos=\d+ flat=(\[.*\])', l)
        if m: FL[(int(m[1]), tuple(eval(m[2])), tuple(eval(m[3])))] = all(x == 'true' for x in re.findall(r'true|false', m[4]))
        m = re.match(r'FLAT1 br=(\d+) g=(\[.*?\]) terms=\d+ all=(\w+) each=(\[.*\])', l)
        if m: FL[(int(m[1]), tuple(eval(m[2])), tuple(eval(m[2])))] = m[3] == 'true' and 'false' not in m[4]
def rk(bi, g, d): a, c = sorted([GI[g], GI[d]]); return PB[(bi, a, c)]
rows = []
for p in P:
    g, d = tuple(p['g']), tuple(p['d'])
    for bi in p['branches']:
        b = B[bi-1]; L = [tuple(x) for x in b['live']]
        gd = tuple(x+y for x, y in zip(g, d))
        # substrata: all branches containing g, d; obstructed ones
        sub = [bj for bj in range(1, len(B)+1) if g in [tuple(x) for x in B[bj-1]['live']] and d in [tuple(x) for x in B[bj-1]['live']]]
        subob = [bj for bj in sub if rk(bj, g, d) > 0]
        rows.append(dict(g=g, d=d, branch=bi, dim=b['dim'], N=b['N'], HH2=b['hh2_formula'],
                         extra_live=sorted(set(L) - {g, d, (0,0,0,0)}), g_plus_d=gd, g_plus_d_live=gd in L,
                         order2_rank=rk(bi, g, d), naive_flat=FL[(bi, g, d)],
                         branches_containing=len(sub), obstructed_on=len(subob)))
with open('pairs_generic.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); [w.writerow(r) for r in rows]
t6 = [r for r in rows if r['order2_rank'] == 0 and not r['naive_flat']]
print(len(rows), "rows;", len(t6), "T6-type (unobstructed at order 2, naive not flat)")
from collections import Counter
print("T6-type: obstructed on some substratum:", Counter(r['obstructed_on'] > 0 for r in t6))
# pairs whose generated stratum has dim >= 2 (relevant for d = 2, 3)
big = [r for r in rows if r['dim'] >= 2]
print("pair-branches with dim >= 2:", len(big), Counter((r['g'] == r['d'], r['order2_rank'] > 0, r['naive_flat']) for r in big))
for r in big:
    if r['g'] != r['d'] and (r['order2_rank'] > 0 or not r['naive_flat']):
        print("  dim", r['dim'], r['g'], r['d'], "branch", r['branch'], "N", r['N'], "rank", r['order2_rank'], "flat", r['naive_flat'], "extra", r['extra_live'])
