"""Lemma 3.7 with beta_l and gamma_l exchanged in the first two products (and variants of the mixed product)."""
import sys
n = int(sys.argv[1]); D = int(sys.argv[2]); MIX = int(sys.argv[3]) if len(sys.argv) > 3 else 0
sys.argv = ['x', str(n)]
exec(open('homotopy.py').read().split("if __name__")[0])
def phi_fixed(beta, alpha, gamma):
    out = {}
    for l in range(n):
        if alpha[l] != 1: continue
        if any(beta[k] for k in range(l+1, n)): continue
        if any(gamma[k] for k in range(l)): continue
        c = (-1) ** sum(beta) % P
        for k in range(l+1, n): c = c * pow(mq(l, k), alpha[k] * (beta[l] + 1), P) % P     # was gamma_l
        for k in range(l): c = c * pow(mq(k, l), alpha[k] * (gamma[l] + 1), P) % P          # was beta_l
        for r in range(n):
            for s in range(r+1, n):
                if r == l or s == l: continue
                if MIX == 0: e = alpha[r] * (alpha[s] + gamma[s]) + alpha[s] * beta[r]
                elif MIX == 1: e = alpha[r] * (alpha[s] + beta[s]) + alpha[s] * gamma[r]
                elif MIX == 2: e = alpha[r] * alpha[s] + alpha[r] * gamma[s] + alpha[s] * gamma[r]
                elif MIX == 3: e = alpha[r] * alpha[s] + alpha[r] * beta[s] + alpha[s] * beta[r]
                elif MIX == 4: e = (alpha[r] * alpha[s] + alpha[s] * beta[r] + alpha[r] * gamma[s]) if r < l < s else 0
                c = c * pow(mq(r, s), e, P) % P
        left = tuple(alpha[k] if k > l else 0 for k in range(n)); right = tuple(alpha[k] if k < l else 0 for k in range(n))
        nb = tuple(beta[k] + gamma[k] + (1 if k == l else 0) for k in range(n))
        add(out, (left, nb, right), c)
    return out
tot, bad, ex = check(phi_fixed, maxdeg=D, verbose=3)
print("n=%d deg<=%d mixed variant %d: %d / %d fail" % (n, D, MIX, bad, tot), ex)
