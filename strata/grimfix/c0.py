import harness as H
def coef_q1(*a):
    s, ex = H.grimley_coef(*a)
    # evaluate at q = 1: the mq factors are -1 at q=1, keep their signs (already in s), drop the monomial
    return s, (0,)*6
H.test(coef_q1, 'Grimley at q=1 (signs only), projected by pi_Q', verbose=8)
