import sys; sys.path.insert(0,'../grimfix')
import os; os.chdir('../grimfix')
import harness as H, corrected as C, schouten as SB
from collections import Counter
T = H.bracket_table(C.coef)
def Sb(g, a1, d, a2):
    A = tuple(i for i in range(4) if a1[i]); Bq = tuple(i for i in range(4) if a2[i])
    return SB.bracket(g, A, d, Bq)
st = Counter(); ex = {}
for (g,i,d,j), o in T.items():
    a1,b1 = H.basis(2,g)[i]; a2,b2 = H.basis(2,d)[j]
    s = Sb(g,a1,d,a2); w = tuple(x+y for x,y in zip(g,d))
    for al3,be3 in H.basis(3,w):
        K = tuple(t for t in range(4) if al3[t]); G = o.get(al3,{}); sv = s.get(K,0)
        key = ('S0' if sv==0 else 'S!=0', 'G0' if not G else 'G%dterms'%len(G))
        st[key]+=1
        if key not in ex: ex[key]=((g,a1,d,a2,al3),G,sv)
    for K in s:
        al3 = tuple(1 if t in K else 0 for t in range(4))
        if al3 not in [a for a,b in H.basis(3,w)]: st['S outside basis']+=1
for k,v in sorted(st.items()): print(k,v, ex.get(k))
print('---- 2-term G with S!=0: check G = S * monomial on live locus? show examples')
import itertools
seen=Counter()
for (g,i,d,j), o in T.items():
    a1,b1 = H.basis(2,g)[i]; a2,b2 = H.basis(2,d)[j]
    s = Sb(g,a1,d,a2); w = tuple(x+y for x,y in zip(g,d))
    for al3,be3 in H.basis(3,w):
        K = tuple(t for t in range(4) if al3[t]); G = o.get(al3,{}); sv = s.get(K,0)
        if len(G)>=2:
            # coefficient sum at q=1
            c1 = sum(G.values()); seen[(len(G), sv, c1)]+=1
print(seen)
