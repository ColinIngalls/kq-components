import harness as H
from grimsym import qq
def coef_fixed(r, x, rp, rpp, d, gam, kap, alp, bet):
    s, ex = H.grimley_coef(r, x, rp, rpp, d, gam, kap, alp, bet)
    acc = [s, list(ex)]
    for k in range(r):                       # missing l = r terms of prod_{k<l} q_{kl}^{beta_k (rho'-beta)_l}
        H.acc_mul(acc, qq(k, r), bet[k] * d[r])
    for l in range(r+1, 4):                  # missing k = r terms of prod_{k<l} q_{kl}^{rho''_k rho'_l}
        H.acc_mul(acc, qq(r, l), rpp[r] * rp[l])
    return acc[0], tuple(acc[1])
if __name__ == '__main__':
    H.test(coef_fixed, 'Thm 3.9 with the boundary terms l = r, k = r restored', verbose=8)
