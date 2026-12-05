"""SUPERSEDED (2026-12-05): this greedy mod-p propagation reported 32 strata without a diagonal rescaling; that was an
artifact (a free scale fixed before a square equation constrained it).  The exact test exact_gauge0.py finds a rescaling on
all 2105 strata.  Kept for the record.
Per branch, at its generic point mod p: corrected bracket on the live HH^2 basis vs log-Schouten (b), both projected
(outputs kept only for live w).  Is there a diagonal rescaling (nonzero scalars per basis element of HH^2_g and HH^3_w)
with G = S * lam3 / (lam2 lam2')?"""
import itertools, random, harness as H, corrected as C, schouten as SB
from collections import Counter
P = H.P
T = H.bracket_table(C.coef)
def Sb(g, a1, d, a2):
    A = tuple(i for i in range(4) if a1[i]); Bq = tuple(i for i in range(4) if a2[i])
    w = tuple(x+y for x, y in zip(g, d)); out = SB.bracket(g, A, d, Bq)
    return {K: c for K, c in out.items() if all(w[l] + (1 if l in K else 0) >= 0 for l in range(4))}
inv = lambda v: pow(v % P, P-2, P)
import os; rng = random.Random(int(os.environ.get("SEED", 5))); stat = Counter(); badb = []; ONLY = set(int(x) for x in os.environ.get("ONLY", "").split(",") if x)
for bi, b in enumerate(H.B, 1):
    if ONLY and bi not in ONLY: rng.random(); continue
    qv = H.branch_Q(b, rng)
    live = [tuple(g) for g in b['live'] if any(g)]
    eqs = []; zp = 0
    for a_, c_ in itertools.combinations_with_replacement(range(len(live)), 2):
        g, d = live[a_], live[c_]; w = tuple(x+y for x, y in zip(g, d))
        if not (H.livew(w, qv) and H.basis(3, w)): continue
        for i, (a1, b1) in enumerate(H.basis(2, g)):
            for j, (a2, b2) in enumerate(H.basis(2, d)):
                o = T[(g, i, d, j)]; s = Sb(g, a1, d, a2)
                for al3, be3 in H.basis(3, w):
                    K = tuple(t for t in range(4) if al3[t])
                    gv = H.ev(o.get(al3, {}), qv); sv = s.get(K, 0) % P
                    if (gv == 0) != (sv == 0): zp += 1; continue
                    if gv == 0: continue
                    eqs.append((('3', w, K), ('2', g, i), ('2', d, j), gv * inv(sv) % P))
    # propagate: roots only among HH^2 nodes; square equations (b2 == c2) solved by a square root mod p
    val = {}; bad = 0; needext = 0
    def sqrt_mod(a):
        a %= P
        if a == 0: return 0
        if pow(a, (P-1)//2, P) != 1: return None
        # Tonelli-Shanks
        Q_, S_ = P-1, 0
        while Q_ % 2 == 0: Q_ //= 2; S_ += 1
        z = 2
        while pow(z, (P-1)//2, P) != P-1: z += 1
        M_, c, t, R = S_, pow(z, Q_, P), pow(a, Q_, P), pow(a, (Q_+1)//2, P)
        while t != 1:
            i2, tt = 0, t
            while tt != 1: tt = tt*tt % P; i2 += 1
            b_ = pow(c, 1 << (M_-i2-1), P); M_, c, t, R = i2, b_*b_ % P, t*b_*b_ % P, R*b_ % P
        return R
    def propagate():
        ch = True
        while ch:
            ch = False
            for a, b2, c2, r in eqs:
                k = [v in val for v in (a, b2, c2)]
                if b2 == c2:
                    if k[1] and not k[0]: val[a] = r * val[b2] * val[b2] % P; ch = True
                    continue
                if k[0] and k[1] and not k[2]: val[c2] = val[a] * inv(r * val[b2]) % P; ch = True
                elif k[0] and k[2] and not k[1]: val[b2] = val[a] * inv(r * val[c2]) % P; ch = True
                elif k[1] and k[2] and not k[0]: val[a] = r * val[b2] * val[c2] % P; ch = True
    nodes2 = sorted(set(v for e in eqs for v in e[1:3]), key=str)
    def attempt(signs):
        global val
        val = {}; picks = 0
        while True:
            propagate()
            sq = [(a, b2, r) for a, b2, c2, r in eqs if b2 == c2 and a in val and b2 not in val]
            if sq:
                a, b2, r = sq[0]; rt = sqrt_mod(val[a] * inv(r))
                if rt is None: return None, picks
                if picks < len(signs) and signs[picks]: rt = (P - rt) % P
                picks += 1; val[b2] = rt; continue
            rest = [v for v in nodes2 if v not in val]
            if not rest: break
            val[rest[0]] = 1
        nb = sum(1 for a, b2, c2, r in eqs if val[a] != r * val[b2] * val[c2] % P)
        return nb, picks
    nb, k = attempt([])
    best = nb
    if nb:
        for m in range(1, min(2 ** k, 4096)):
            nb2, _ = attempt([(m >> t) & 1 for t in range(k)])
            if nb2 is not None and nb2 < best: best = nb2
            if best == 0: break
    bad = best if best is not None else 999
    key = 'diagonal gauge OK' if (zp == 0 and bad == 0) else ('zero-pattern mismatch' if zp else 'gauge-inconsistent')
    stat[key] += 1
    if key != "diagonal gauge OK" and len(badb) < 40: badb.append((bi, b['codim'], b['N'], zp, bad, len(eqs)))
print(dict(stat)); print(badb)
