# Independent check of the tangent cone criterion: quadrics obstructing second-order lifts at R_Q, computed from the
# rank condition alone (no bracket formula, no families), compared with K_2 = sum t_g*L_g^perp (+ t_g t_-g).
import random, itertools, sys
P=1000003; rnd=random.Random(5)
inv=lambda a:pow(a%P,P-2,P)
pairs=list(itertools.combinations(range(4),2))
def rref(M):
    M=[r[:] for r in M]; piv=[]; r=0; n=len(M[0]) if M else 0
    for c in range(n):
        p=next((i for i in range(r,len(M)) if M[i][c]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; k=inv(M[r][c]); M[r]=[x*k%P for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]:
                f=M[i][c]; M[i]=[(x-f*y)%P for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    return M[:r],piv
def null(M,n):
    R,piv=rref(M); free=[c for c in range(n) if c not in piv]; out=[]
    for f in free:
        v=[0]*n; v[f]=1
        for row,p in zip(R,piv): v[p]=-row[f]%P
        out.append(v)
    return out
def mat(A,B):
    Bt=list(zip(*B)); return [[sum(x*y for x,y in zip(r,c) if x)%P for c in Bt] for r in A]
def C(R):
    out=[]
    for r in R:
        for v in range(4):
            a=[0]*64; b=[0]*64
            for m in range(16):
                if r[m]: a[m*4+v]=r[m]; b[v*16+m]=r[m]
            out.append(a); out.append(b)
    return out
W=sorted({tuple(t.count(i)-s.count(i) for i in range(4)) for s in pairs for t in itertools.combinations_with_replacement(range(4),2)}-{(0,)*4})
def chars(w): return [[(w[i] if l==j else -w[j] if l==i else 0) for i,j in pairs] for l in range(4) if w[l]>=0]
def quad(q):
    S=[]
    for w in W:
        ok=True
        for c in chars(w):
            v=1
            for x,e in zip(q,c): v=v*pow(x if e>=0 else inv(x),abs(e),P)%P
            ok&=(v==1)
        if ok: S.append(w)
    R=[]; 
    for (i,j),x in zip(pairs,q):
        r=[0]*16; r[4*j+i]=1; r[4*i+j]=-x%P; R.append(r)
    comp=[4*i+j for i in range(4) for j in range(i,4)]   # ordered monomials
    var=[(a,m) for a in range(6) for m in comp]           # graph chart, 60 coordinates
    CR=C(R); N=[list(x) for x in zip(*null(CR,64))]; L=null([list(x) for x in zip(*CR)],48)
    assert len(L)==4 and len(N[0])==20
    def dC(k):
        a,m=var[k]; Z=[[0]*16 for _ in range(6)]; Z[a][m]=1; return C(Z)
    D=[dC(k) for k in range(60)]
    lin=[[x for r in mat(mat(L,Dk),N) for x in r] for Dk in D]     # 60 x 80
    T=null([list(x) for x in zip(*lin)],60); 
    ann=null(lin,80)                                              # functionals killing corrections
    # C^+ : choose 44 rows/cols
    _,pc=rref(CR); _,pr=rref([list(x) for x in zip(*CR)])
    sub=[[CR[i][j] for j in pc]+[int(a==b) for b in range(44)] for a,i in enumerate(pr)]
    X,_=rref(sub); X=[r[44:] for r in X]
    n=len(T)
    CT=[]
    for t in T:
        Z=[[0]*16 for _ in range(6)]
        for (a,m),x in zip(var,t): Z[a][m]=x
        CT.append(C(Z))
    LCs=[[[r[j] for j in pr0] for r in mat(L,c)] for c in CT for pr0 in [pc]]
    CNs=[[mat([c[i] for i in pr],N)][0] for c in CT]
    LX=[mat(l,X) for l in LCs]
    cols=[]
    for i in range(n):
        for j in range(i,n):
            v=[x for r in mat(LX[i],CNs[j]) for x in r]
            if i!=j:
                w=[x for r in mat(LX[j],CNs[i]) for x in r]; v=[(x+y)%P for x,y in zip(v,w)]
            cols.append([sum(a*b for a,b in zip(f,v))%P for f in ann])
    rk=len(rref([list(x) for x in zip(*cols)])[1])
    Qr,_=rref([list(x) for x in zip(*cols)])
    return S,n,rk,T,var,Qr
def expected(q,S,T,var,Qr):
    # quadrics K_2 in the coordinates of T_pM: t_g = entry of the unit term, u_ij = log derivative
    n=len(T); idx={v:k for k,v in enumerate(var)}
    def lf(a,m,s=1): return [t[idx[(a,m)]]*s%P for t in T]
    u=[lf(a,4*i+j,inv(-q[a])) for a,(i,j) in enumerate(pairs)]
    tt={}
    for w in S:
        neg=[i for i in range(4) if w[i]==-1]; pos=[i for i in range(4) for _ in range(max(w[i],0))]
        if len(neg)!=2: return None
        tt[w]=lf(pairs.index(tuple(neg)),4*pos[0]+pos[1])
    def prod(f,g):
        return [((f[i]*g[j]+f[j]*g[i]) if i!=j else f[i]*g[i])%P for i in range(n) for j in range(i,n)]
    K=[]
    for w in S:
        for c in chars(w):
            K.append(prod(tt[w],[sum(e*x[k] for e,x in zip(c,u))%P for k in range(n)]))
        m=tuple(-x for x in w)
        if m in tt and w<m: K.append(prod(tt[w],tt[m]))
    return len(rref(K)[1]), len(rref(K+Qr)[1])
if __name__=='__main__':
    r=lambda:rnd.randrange(2,P)
    u,v,a,b=r(),r(),r(),r(); U,V=inv(u),inv(v); p=lambda x,n:pow(x if n>=0 else inv(x),abs(n),P)
    z=next(p(x,(P-1)//3) for x in range(2,99) if p(x,(P-1)//3)!=1) if (P-1)%3==0 else None
    pt={'empty':(u,v,a,b,r(),r()),
     'F1':(u,a*a*U%P,a,b,v,V),'F2':(u,inv(a*b*(a*v)) if 0 else None,),
     'D1':(u,U,u,v*p(u,-4)%P,u*u*V%P,v),'D2':(u,p(u,6)*v%P,p(u,-6)*V%P,u,p(u,-3),v),
     'D3':(p(u*v%P,2),U*V%P,u*v%P,p(u,-5)*p(v,-4)%P,u,v),
     'D4+':(U,v*p(u,-2)%P,u*V%P,1,u,v),'D4-':(-U%P,-v*p(u,-2)%P,u*V%P,-1%P,u,v),
     'D5':(p(u,-2),v*p(u,-3)%P,p(u,3)*V%P,u,p(u,3),v),
     'D6+':(v,u,U,U*p(v,-2)%P,u,v),'D6-':(-v%P,u,U,U*p(v,-2)%P,u,v),
     'D7':(U,v,V,u,u,v),'D7z':(U*z%P,v,V,u*z%P,u,v) if z else None,
     'D8':(-1%P,u*V%P,U*v%P,U,u,v),
     'F3-':(u,U,-1%P,b,v,V),'G':(u,U,1,b,v,V)}
    # F2: q13 q23 q34=1, q34=q14 q24
    q34=a*v%P; pt['F2']=(u,b,a,inv(b*q34),v,q34)
    # opposite weights +-(-1,-1,1,1): also q13 q14 q... solve: -g needs q12*q13... use chars numerically
    # -g=(1,1,-1,-1): l=1: q12 = q13 q14 ; l=2: q12 q23 q24 = 1
    q14,q24=a,v; q34=q14*q24%P
    # q13 q23 = 1/q34, q13 = q12/q14, q23=1/(q12 q24): product = 1/(q14 q24) ok
    pt['opp']=(u,u*inv(q14)%P,q14,inv(u*q24),q24,q34)
    pt['P']=(1,a,inv(a),b,inv(b),inv(a*b)); 
    for k,q in pt.items():
        if q is None: continue
        S,n,rk,T,var,Qr=quad(q); print(k,S,'dimT',n,'quadrics',rk,'K2, K2+computed:',expected(q,S,T,var,Qr),flush=True)
