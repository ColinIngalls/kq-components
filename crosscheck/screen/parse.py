import re, json, sys
from fractions import Fraction
src = '../data/maximal_relations.txt'
fams = []; cur = None
for line in open(src):
    if line.startswith('#') or not line.strip(): continue
    if re.match(r'^F\d+\s', line):
        f = line.split(); cur = {'label': f[0], 'family': f[1], 'stratum': int(f[3]), 'head': line.strip(), 'rels': []}; fams.append(cur)
    else: cur['rels'].append(line.strip())
def split_top(s, sep):
    out, depth, buf = [], 0, ''
    i = 0
    while i < len(s):
        c = s[i]
        if c == '(': depth += 1
        if c == ')': depth -= 1
        if depth == 0 and s.startswith(sep, i): out.append(buf); buf = ''; i += len(sep); continue
        buf += c; i += 1
    out.append(buf); return out
WORD = re.compile(r'(x\d(?:\^2)?(?:\*x\d)?)$')
def parse_mono(c):
    """c: product/quotient of factors; returns (sign*rational, {sym: exp}) or None if not a monomial"""
    c = c.strip()
    if c in ('', '+'): return (Fraction(1), {})
    if c == '-': return (Fraction(-1), {})
    num, exps = Fraction(1), {}
    # tokenise into factors with operators * and /
    toks = re.findall(r'[*/]|\([^()]*\)|[^*/()]+', c)
    op = '*'
    for t in toks:
        if t in '*/': op = t; continue
        sgn = 1 if op == '*' else -1
        t = t.strip()
        if t.startswith('('):
            inner = t[1:-1]
            if re.search(r'[+]|(?<!^)-', inner): return None
            r = parse_mono(inner)
            if r is None: return None
            num = num * r[0] ** sgn
            for k, v in r[1].items(): exps[k] = exps.get(k, 0) + sgn * v
            continue
        neg = t.startswith('-')
        if neg: t = t[1:]; num = -num
        m = re.match(r'^([A-Za-z$.0-9_]+?)(?:\^(-?\d+))?$', t)
        if not m: return None
        base, e = m.group(1), int(m.group(2) or 1)
        if re.match(r'^\d+$', base): num = num * Fraction(int(base)) ** (sgn * e)
        else: exps[base] = exps.get(base, 0) + sgn * e
    return (num, {k: v for k, v in exps.items() if v})
def parse_rel(r):
    terms = []
    for t in split_top(r.replace(' - ', ' + -'), ' + '):
        t = t.strip()
        m = WORD.search(t)
        if not m: return None
        w = m.group(1); c = t[:m.start()].rstrip('*')
        if w.count('^'): word = (int(w[1]), int(w[1]))
        else: a, b = w.split('*'); word = (int(a[1]), int(b[1]))
        pm = parse_mono(c)
        if pm is None: return ('NONMONO', t)
        terms.append((word, str(pm[0]), pm[1]))
    return terms
bad = 0
for F in fams:
    F['parsed'] = []
    for r in F['rels']:
        p = parse_rel(r)
        if p is None or p[0] == 'NONMONO': print('PARSEFAIL', F['label'], r, p); bad += 1; p = None
        F['parsed'].append(p)
json.dump(fams, open('../data/fams.json', 'w'), indent=1)
print(len(fams), 'families, parse failures', bad)
