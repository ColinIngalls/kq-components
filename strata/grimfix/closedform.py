"""Corrected Theorem 3.9 in Grimley's notation (closed form Q'), compared symbolically with corrected.py."""
import itertools, harness as H, corrected as C
from grimsym import qq, mq
def coef_closed(r, x, rp, rpp, d, gam, kap, alp, bet):
    n = 4; acc = [(-1) ** (sum(d) * (sum(bet) + 1)), [0]*6]
    for s in range(r): H.acc_mul(acc, mq(s, r), alp[s] * (rpp[r] + 1))                          # (1)
    for k in range(n):
        for l in range(k+1, n):
            if l <= r: H.acc_mul(acc, qq(k, l), bet[k] * d[l])                                 # (2) k < l <= r
            if k >= r: H.acc_mul(acc, qq(k, l), rpp[k] * bet[l])                               # (3) r <= k < l
    for s in range(r+1, n): H.acc_mul(acc, mq(r, s), alp[s] * (d[r] + 1))                      # (4)
    for t in range(r):
        for u in range(r+1, n): H.acc_mul(acc, mq(t, u), alp[t]*alp[u] + alp[u]*d[t] + alp[t]*rpp[u])   # (5) t < r < u
    for s in range(r):                                                                          # (6)-(8) as printed
        for v in range(s+1, n): H.acc_mul(acc, mq(s, v), -alp[s] * gam[v])
    for v in range(r):
        for s in range(r+1, n): H.acc_mul(acc, mq(v, s), -(gam[v] + alp[v]) * alp[s])
    for s in range(r+1, n):
        for v in range(r, s): H.acc_mul(acc, mq(v, s), -gam[v] * alp[s])
    return acc[0], tuple(acc[1])
T1 = H.bracket_table(C.coef); T2 = H.bracket_table(coef_closed)
same = sum(1 for k in T1 if T1[k] == T2[k]); print("brackets identical:", same, "of", len(T1))
diff = [k for k in T1 if T1[k] != T2[k]][:3]
for k in diff: print(k, T1[k], T2[k])
