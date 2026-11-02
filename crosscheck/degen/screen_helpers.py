import re, json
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

