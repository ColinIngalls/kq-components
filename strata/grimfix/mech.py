"""Theorem 3.9 recomputed mechanically from its ingredients (Grimley's proof): diagonal Delta_K (all k<l), the
Koszul sign, phi of Lemma 3.7 with beta -> rho'-beta, gamma -> rho'', l -> r, and the product
x_{r+1..n}^alpha x^gamma x_{1..r-1}^alpha reordered in Lambda_q (x_i x_j = -q_ij x_j x_i, x_i^2 = 0)."""
import harness as H
from grimsym import qq, mq
def reorder(word):
    """returns (sign, exponent vector) or None if zero"""
    w = list(word); acc = [1, [0]*6]
    if len(set(w)) < len(w): return None
    for i in range(len(w)):
        for j in range(len(w) - 1 - i):
            if w[j] > w[j+1]:
                H.acc_mul(acc, mq(w[j], w[j+1]), 1)      # x_a x_b = -q_ab x_b x_a
                w[j], w[j+1] = w[j+1], w[j]
    return acc
def make_coef(lemma_sub=True, diag_full=True, mixed_variant=0):
    def coef(r, x, rp, rpp, d, gam, kap, alp, bet):
        n = 4; acc = [(-1) ** (sum(d) * (sum(bet) + 1)), [0]*6]
        # diagonal (Delta tensor 1) Delta: prod_{k<l} q_kl^{rho''_k rho'_l + beta_k (rho'-beta)_l}
        for k in range(n):
            for l in range(k+1, n):
                e = rpp[k]*rp[l] + bet[k]*d[l]
                if not diag_full and not ((k < l < r and True) or (r < k)): pass
                H.acc_mul(acc, qq(k, l), e)
        # phi (Lemma 3.7) with beta' = d = rho'-beta, gamma' = rho'', l = r
        for k in range(r+1, n): H.acc_mul(acc, mq(r, k), alp[k]*(rpp[r]+1))
        for k in range(r):      H.acc_mul(acc, mq(k, r), alp[k]*(d[r]+1))
        for t in range(n):
            for u in range(t+1, n):
                if t == r or u == r: continue
                if mixed_variant == 0: e = alp[t]*(alp[u]+rpp[u]) + alp[u]*d[t]     # Lemma 3.7 substituted
                else:                  e = alp[t]*(alp[u]+rpp[u]) + alp[t]*d[u]     # as printed in Thm 3.9
                H.acc_mul(acc, mq(t, u), e)
        # apply x^gam eps*_kap: x_{r+1..n}^alpha * x^gam * x_{1..r-1}^alpha
        word = [j for j in range(r+1, n) if alp[j]] + [j for j in range(n) if gam[j]] + [j for j in range(r) if alp[j]]
        ro = reorder(word)
        if ro is None: return None
        acc[0] *= ro[0]
        for k in range(6): acc[1][k] += ro[1][k]
        return acc[0], tuple(acc[1])
    return coef
if __name__ == '__main__':
    for mv in (0, 1):
        H.test(make_coef(mixed_variant=mv), 'mechanical, mixed exponent %s' % ('Lemma 3.7' if mv == 0 else 'as in Thm 3.9'), verbose=4)
