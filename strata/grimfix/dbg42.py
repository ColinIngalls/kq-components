import exact_gauge as X, random, cyc
H = X.H; P = H.P
for bi in [42, 116, 245, 522]:
    b = X.B[bi-1]; r = X.analyse(bi, b); rng = random.Random(3); q = H.branch_Q(b, rng)
    # mod-p ratios from H.ev
    rat = []
    for (n3, n2a, n2b, v, c, sv) in r['eqs']:
        _, w, K = n3; _, g, i = n2a; _, d, j = n2b
        al3 = tuple(1 if t in K else 0 for t in range(4))
        gv = H.ev(X.T[(g, i, d, j)].get(al3, {}), q); rat.append(gv * pow(sv % P, P-2, P) % P)
    ker = cyc.left_kernel([[0]] if not r['eqs'] else [[ (1 if r['nodelist'][k]==e[0] else 0) - (1 if r['nodelist'][k]==e[1] else 0) - (1 if r['nodelist'][k]==e[2] else 0) for k in range(len(r['nodelist']))] for e in r['eqs']])
    badp = 0
    for n in ker:
        v = 1
        for e, ne in enumerate(n): v = v * pow(rat[e], ne % (P-1), P) % P
        badp += (v != 1)
    print(bi, 'exact bad', len(r['bad']), 'modp kernel relations violated', badp, 'of', len(ker), [n for n in ker][:2])
