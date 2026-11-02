import json, itertools, csv
fams = json.load(open('../data/fams.json'))
meta = {r['label']: r for r in csv.DictReader(open('../data/maximal_families.csv'))}
import re
def words_of(rel_str):
    out = []
    for m in re.finditer(r'x(\d)\^2|x(\d)\*x(\d)', rel_str):
        if m.group(1): out.append((int(m.group(1)),)*2)
        else: out.append((int(m.group(2)), int(m.group(3))))
    return out
stats = {}
for F in fams:
    W = [words_of(r) for r in F['rels']]
    pairs = [set(frozenset(w) for w in ws if w[0] != w[1] and (w[1], w[0]) in ws) for ws in W]
    # assignment of distinct principal pairs
    ok = any(len(set(c)) == 6 for c in itertools.product(*[list(p) or [None] for p in pairs]) if None not in c)
    mono = all(p is not None for p in F['parsed'])
    F['skew'] = ok; F['mono'] = mono
    key = ('skew' if ok else 'NONSKEW') + ('/mono' if mono else '/nonmono')
    stats.setdefault(key, []).append(F['label'])
for k, v in stats.items(): print(k, len(v), ' '.join(v))
json.dump(fams, open('../data/fams.json', 'w'), indent=1)
