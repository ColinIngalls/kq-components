"""Corrected Theorem 3.9 (n = 4, G = 1): Negron-Witherspoon circle product with the corrected homotopy of Lemma 3.7,
assembled mechanically (diagonal in full, Koszul sign, phi, product reordered in Lambda_q)."""
import harness as H
from grimsym import qq, mq
from mech import reorder
def coef(r, x, rp, rpp, d, gam, kap, alp, bet):
    n = 4; acc = [(-1) ** (sum(d) * (sum(bet) + 1)), [0]*6]
    for k in range(n):
        for l in range(k+1, n): H.acc_mul(acc, qq(k, l), rpp[k]*rp[l] + bet[k]*d[l])
    for k in range(r+1, n): H.acc_mul(acc, mq(r, k), alp[k]*(d[r]+1))          # corrected: d_r (was rho''_r)
    for k in range(r):      H.acc_mul(acc, mq(k, r), alp[k]*(rpp[r]+1))        # corrected: rho''_r (was d_r)
    for t in range(r):
        for u in range(r+1, n):                                                 # corrected: only t < r < u
            H.acc_mul(acc, mq(t, u), alp[t]*alp[u] + alp[u]*d[t] + alp[t]*rpp[u])
    word = [j for j in range(r+1, n) if alp[j]] + [j for j in range(n) if gam[j]] + [j for j in range(r) if alp[j]]
    ro = reorder(word)
    if ro is None: return None
    acc[0] *= ro[0]
    for k in range(6): acc[1][k] += ro[1][k]
    return acc[0], tuple(acc[1])
if __name__ == '__main__':
    for seed in (1, 2):
        H.test(coef, 'corrected Thm 3.9 (seed %d)' % seed, seed=seed, verbose=8)
