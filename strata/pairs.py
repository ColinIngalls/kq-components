#!/usr/bin/env python3
"""For each unordered pair {g, d} of nonzero weights (g = d allowed): the components of ker(L_{g,d}), as branch indices
(1-based, order of branches.json), with their live sets.  -> pairs.json"""
import json, itertools, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import strata as S
keys = list(S.branches.keys())
idx = {k: i+1 for i, k in enumerate(keys)}
NZ = [g for g in S.G if any(g)]
out = []
for a, b in itertools.combinations_with_replacement(NZ, 2):
    d, cs = S.components(S.lat({a, b}))
    brs = []
    for c in cs:
        L = S.live(c); brs.append(idx[S.canon(c, L)])
    out.append({"g": a, "d": b, "dim": d, "branches": brs})
json.dump(out, open("pairs.json", "w"))
print(len(out), "pairs;", sum(len(p["branches"]) for p in out), "pair-branches")
