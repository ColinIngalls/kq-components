import json, itertools, re
fams = json.load(open('../data/fams.json'))
def words_of(rel_str):
    out = []
    for m in re.finditer(r'x(\d)\^2|x(\d)\*x(\d)', rel_str):
        if m.group(1): out.append((int(m.group(1)),)*2)
        else: out.append((int(m.group(2)), int(m.group(3))))
    return out
lines = []
for F in fams:
    if not F['skew']: continue
    W = [words_of(r) for r in F['rels']]
    pairs = [[frozenset(w) for w in ws if w[0] != w[1] and (w[1], w[0]) in ws] for ws in W]
    choice = next(c for c in itertools.product(*pairs) if len(set(c)) == 6)
    syms = sorted(set(re.findall(r'\$\.(\d+)', ' '.join(F['rels']))), key=int)
    ss = sorted(set(re.findall(r'\bs(\d+)\b', ' '.join(F['rels']))), key=int)
    hasz = bool(re.search(r'\bz\b', ' '.join(F['rels'])))
    N = int(re.search(r'N=(\d+)', F['head']).group(1))
    rels = [re.sub(r'\$\.(\d+)', r'p_\1', r) for r in F['rels']]
    princ = [sorted(c) for c in choice]
    lines.append('{"%s", %d, %d, {%s}, {%s}, %s, {%s}, {%s}}' % (F['label'], F['stratum'], N,
        ','.join('"s%s"' % s for s in ss), ','.join('"p_%s"' % s for s in syms), 'true' if hasz else 'false',
        ','.join('"%s"' % r for r in rels), ','.join('{%d,%d}' % tuple(p) for p in princ)))
open('skew_data.m2', 'w').write('SKEW = {\n' + ',\n'.join(lines) + '\n};\n')
print(len(lines))
