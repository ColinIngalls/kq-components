# mk_degen.py (2026-11-02): M2 jobs for the parameter-degeneration K_Q screen of selected maximal families (job 4).
# For random (w, m): x_i -> e^{w_i} x_i, params p_k, s_k -> e^{m_k} * (random rational), optional unipotent move inside an
# eta-block; exact limit of the row space in Gr(6,16) as e -> 0 (DVR row reduction over K[e]); test for a K_Q.
import json, re, sys
from screen_helpers import rel_terms, blocks
F = {f['label']: f for f in json.load(open('../data/fams.json'))}
for L in sys.argv[1:]:
    f = F[L]; t = ' '.join(f['rels'])
    params = sorted(set(re.findall(r'\$\.(\d+)', t)), key=int); svars = sorted(set(re.findall(r'\bs\d+\b', t)))
    N = int(re.search(r'N=(\d+)', f['head']).group(1)); usez = bool(re.search(r'\bz\b', t))
    names = ['p_%s' % k for k in params] + svars
    rows = []
    for r in f['rels']:
        rows.append('{' + ', '.join('(%s, %d, %d)' % (re.sub(r'\$\.(\d+)', r'p_\1', c), a, b) for c, (a, b) in rel_terms(r)) + '}')
    blk = blocks(f['head'])
    open('degen_%s.m2' % L, 'w').write(f'''-- degen_{L}.m2: parameter-degeneration K_Q screen for {L} ({f['head'][:80]})
load "degen_lib.m2";
LABEL = "{L}"; BLOCKS = {json.dumps(blk).replace('[', '{').replace(']', '}')};
Kz = {'toField(QQ[z]/ideal(sub(cyclotomic ' + str(N) + ', {(ring cyclotomic ' + str(N) + ')_0 => z})))' if usez else 'QQ'};
A = Kz[{', '.join(names)}];
{'z = Kz_0;' if usez else ''}
FAMRELS = {{{', '.join(rows)}}};
runScreen(A, FAMRELS, {len(names)}, 4000, 1);
''')
    print(L, names, 'N', N, 'z', usez, 'blocks', blk)
