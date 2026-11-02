# strata_table.py (2026-11-02): Table tab:strata of main_complete.tex directly from branches.json:
# live sets up to S4 (S4 permuting the 4 coordinates of the weights), by codimension and dim HH^2_0.
import json, itertools, collections, sys
B = json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'branches.json'))
def canon(live):
    return min(tuple(sorted(tuple(w[p] for p in perm) for w in live)) for perm in itertools.permutations(range(4)))
orb = {}
for b in B:
    key = canon(b['live'])
    val = (b['codim'], b['hh2_formula'])
    if key in orb and orb[key] != val: print('INCONSISTENT', key, orb[key], val)
    orb[key] = val
cnt = collections.Counter(orb.values())
codims = sorted({c for c, h in cnt}); hs = sorted({h for c, h in cnt})
print('dimHH2_0 \\ codim', codims)
for h in hs: print(h, [cnt.get((c, h), 0) for c in codims])
print('total', [sum(cnt.get((c, h), 0) for h in hs) for c in codims])
print('branches per codim', [sum(1 for b in B if b['codim'] == c) for c in codims])
