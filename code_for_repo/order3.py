# Does v = sum of unit terms at Q lift to k[t]/t^4 for SOME choice of second-order term?  (linear problem)
from cone import *
def lift3(q,terms):
    R=[]
    for (i,j),x in zip(pairs,q):
        r=[0]*16; r[4*j+i]=1; r[4*i+j]=-x%P; R.append(r)
    comp=[4*i+j for i in range(4) for j in range(i,4)]; var=[(a,m) for a in range(6) for m in comp]
    tr=lambda M:[list(x) for x in zip(*M)]
    CR=C(R); N=tr(null(CR,64)); L=null(tr(CR),48)
    def Cv(t):
        Z=[[0]*16 for _ in range(6)]
        for (a,m),x in zip(var,t): Z[a][m]=x%P
        return C(Z)
    add=lambda *M:[[sum(c)%P for c in zip(*rows)] for rows in zip(*M)]
    neg=lambda M:[[-x%P for x in r] for r in M]
    _,pc=rref(CR); _,pr=rref(tr(CR)); X,_=rref([[CR[i][j] for j in pc]+[int(a==b) for b in range(44)] for a,i in enumerate(pr)]); X=[r[44:] for r in X]
    def divC(M): # S with S*C0=M (rows of M in rowspace C0)
        Y=mat([[r[j] for j in pc] for r in M],X); out=[]
        for r in Y:
            s=[0]*48
            for a,i in enumerate(pr): s[i]=r[a]
            out.append(s)
        return out
    E=[Cv([int(k==l) for l in range(60)]) for k in range(60)]
    flat=lambda M:[x for r in M for x in r]
    lin=[flat(mat(mat(L,Ek),N)) for Ek in E]
    v=[0]*60
    for (pr_,mon),c in terms.items(): v[var.index((pairs.index(pr_),mon[0]*4+mon[1]))]=-c%P
    C1=Cv(v); assert not any(flat(mat(mat(L,C1),N)))
    S1=neg(divC(mat(L,C1))); b=flat(mat(mat(S1,C1),N))
    aug=tr(lin+[b]); Rr,piv=rref(aug)
    if 60 in piv: return 'obstructed at order 2'
    x=[0]*60
    for row,p_ in zip(Rr,piv): x[p_]=-row[60]%P
    T=null(tr(lin),60)
    def third(c2,base):
        S2=neg(divC(add(mat(S1,C1),mat(L,c2)) if base else mat(L,c2)))
        return flat(mat(add(mat(S2,C1),mat(S1,c2)),N))
    const=third(Cv(x),True); cols=lin+[third(Cv(t),False) for t in T]
    r0=len(rref(cols)[1]); r1=len(rref(cols+[const])[1])
    return 'lifts to order 3' if r0==r1 else 'obstructed at order 3'
r=lambda:rnd.randrange(2,P)
g=((0,1),(2,3)); h=((2,3),(1,1)); j=((2,3),(0,0)); mg=((2,3),(0,1))
for name,q12 in (('P, q12=1',1),('D8, q12=-1',P-1)):
    A,B=r(),r()
    q=(1,A,inv(A),B,inv(B),inv(A*B)) if q12==1 else None
    if q is None: u,v=r(),r(); q=(P-1,u*inv(v)%P,inv(u)*v%P,inv(u),u,v)
    for nm,t in (('g+h',(g,h)),('g+j',(g,j)),('g+h+j',(g,h,j)),('h+j',(h,j)),('g',(g,)),('g+(-g)',(g,mg))):
        if q12!=1 and mg in t: continue
        print(name,nm,lift3(q,{k:r() for k in t}),flush=True)
A=r(); q=(1,A,inv(A),P-A,inv(P-A),inv(-A*A)); print('P with B=-A, g+h:',lift3(q,{g:r(),h:r()}))
