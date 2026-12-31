# Random exact tests of the statements used in the proof. Not part of the proof.
# python3 check.py     (n = 2..6, about 1 minute; standard library only; ring ranks mod 2147483647, the rest exact)
import itertools as it, random, math, time
from fractions import Fraction
P=2_147_483_647
def det(M):
    M=[list(r) for r in M]; n=len(M); s=1; prev=1
    for k in range(n-1):
        if M[k][k]==0:
            for i in range(k+1,n):
                if M[i][k]: M[k],M[i]=M[i],M[k]; s=-s; break
            else: return 0
        for i in range(k+1,n):
            for j in range(k+1,n): M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])//prev
        prev=M[k][k]
    return s*M[-1][-1] if n else 1
def degree(Y,u):
    n=len(Y); tot=0
    for s in it.product((0,1),repeat=n):
        cols=[Y[i][s[i]] for i in range(n)]
        D=det([[c[i] for c in cols] for i in range(n)]); assert D
        co=[Fraction(det([[(u[i] if j==k else cols[j][i]) for j in range(n)] for i in range(n)]),D) for k in range(n)]
        assert not (all(c>=0 for c in co) and 0 in co), "u on a wall"
        if all(c>0 for c in co): tot+=(1 if D>0 else -1)*(-1)**sum(s)
    return tot
def positive(vecs):   # n+1 vectors in R^n: is there a strictly positive dependency
    sg=set()
    for k in range(len(vecs)):
        d=det([v for j,v in enumerate(vecs) if j!=k]); assert d
        sg.add((d>0)==(k%2==0))
    return len(sg)==1
def count_A(Y):
    n=len(Y); A=[0]*n
    for l in range(n):
        o=[i for i in range(n) if i!=l]
        for s in it.product((0,1),repeat=n-1):
            A[l]+=positive([Y[l][0],Y[l][1]]+[Y[i][t] for i,t in zip(o,s)])
    return A
def gp(pts):
    return all(det([[1]+list(pts[k]) for k in S])!=0 for S in it.combinations(range(len(pts)),len(pts[0])+1))
def facets(pts):
    d=len(pts[0]); out=[]
    for F in it.combinations(range(len(pts)),d):
        sg=set()
        for j in range(len(pts)):
            if j not in F:
                sg.add(det([[1]+list(pts[k]) for k in F]+[[1]+list(pts[j])])>0)
                if len(sg)>1: break
        if len(sg)==1: out.append(F)
    return out
def rank_mod(rows):
    piv={}; r=0
    for row in rows:
        row=dict(row)
        while row:
            k=max(row)
            if k in piv:
                c=row[k]
                for kk,vv in piv[k].items():
                    row[kk]=(row.get(kk,0)-c*vv)%P
                    if row[kk]==0: del row[kk]
            else:
                inv=pow(row[k],P-2,P); piv[k]={kk:vv*inv%P for kk,vv in row.items()}; r+=1; break
    return r
def ring_data(pts,n):
    d=n-1; F=facets(pts); verts=sorted({v for f in F for v in f}); nv=len(verts)
    tot=[sum(pts[v][k] for v in verts) for k in range(d)]
    q={j:[nv*pts[j][k]-tot[k] for k in range(d)] for j in range(len(pts))}
    faces={frozenset(c) for f in F for r in range(d+1) for c in it.combinations(f,r)}
    tf={f for f in faces if len({v//2 for v in f})==len(f)}
    def monos(i):
        out=[]
        for f in tf:
            k=len(f)
            if k>i or (i>0 and k==0): continue
            for cuts in (it.combinations(range(1,i),k-1) if k else [()]):
                b=(0,)+cuts+(i,) if k else ()
                out.append(tuple((v,b[t+1]-b[t]) for t,v in enumerate(sorted(f))))
        return out
    def times(m,v):
        e=dict(m); e[v]=e.get(v,0)+1
        return tuple(sorted(e.items())) if frozenset(e) in tf else None
    B=[monos(i) for i in range(d+1)]; ix=[{m:k for k,m in enumerate(b)} for b in B]
    rels=[[] for _ in range(d+1)]
    for i in range(1,d+1):
        for m in B[i-1]:
            for r in range(d):
                row={}
                for v in verts:
                    t=times(m,v)
                    if t is not None and q[v][r]%P: row[ix[i][t]]=q[v][r]%P
                rels[i].append(row)
    dimR=[len(B[i])-rank_mod(rels[i]) for i in range(d+1)]
    lef=True
    for i in range((d+1)//2):
        rows=[]
        for m in B[i]:
            vec={m:1}
            for _ in range(d-2*i):
                new={}
                for mm,c in vec.items():
                    for v in verts:
                        t=times(mm,v)
                        if t is not None: new[t]=(new.get(t,0)+c)%P
                vec=new
            rows.append({ix[d-i][k]:c for k,c in vec.items() if c})
        lef&=rank_mod(rels[d-i]+rows)==len(B[d-i])
    edges={f for f in faces if len(f)==2}
    return dict(rain=sum(len({v//2 for v in f})==d for f in F),dimR=dimR,lef=lef,
        twin=sum(frozenset({2*c,2*c+1}) in edges for c in range(n)),hidden=2*n-nv,
        T=[sum(math.comb(n,j) for j in range(i+1)) for i in range(n)])
def dual_vectors(pts):
    n=len(pts[0])+1; N=len(pts)
    M=[[Fraction(1)]*N]+[[Fraction(p[k]) for p in pts] for k in range(n-1)]
    piv=[]; r=0
    for c in range(N):
        p=next((i for i in range(r,n) if M[i][c]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; M[r]=[x/M[r][c] for x in M[r]]
        for i in range(n):
            if i!=r and M[i][c]:
                f=M[i][c]; M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
    K=[]
    for f in [c for c in range(N) if c not in piv]:
        v=[Fraction(0)]*N; v[f]=Fraction(1)
        for i,c in enumerate(piv): v[c]=-M[i][f]
        l=math.lcm(*[x.denominator for x in v]); K.append([int(x*l) for x in v])
    assert len(K)==n
    return [([K[r][2*i] for r in range(n)],[K[r][2*i+1] for r in range(n)]) for i in range(n)]
def sample(n,mode):
    d=n-1
    if n==2: mode='uniform'
    while True:
        if mode=='uniform': p=[[random.randint(-40,40) for _ in range(d)] for _ in range(2*n)]
        elif mode=='moment': p=[[t**k for k in range(1,d+1)] for t in random.sample(range(-12,13),2*n)]
        else:
            p=[]
            for c in range(n if mode=='twins' else 2*n):
                v=[random.gauss(0,1) for _ in range(d)]; s=math.sqrt(sum(x*x for x in v))
                for _ in range(2 if mode=='twins' else 1):
                    p.append([round(1000*x/s+(random.gauss(0,60) if mode=='twins' else 0)) for x in v])
        if gp(p): return p
def run(n,cnt,dual=True):
    M=math.comb(n-1,(n-1)//2); st=dict(cases=cnt,bad=0,maxA=0,maxD=0,with_twin_edge=0,with_hidden=0)
    for t in range(cnt):
        p=sample(n,['uniform','sphere','moment','twins'][t%4]); r=ring_data(p,n); R=r['dimR']; d=n-1
        ok=r['rain']<=sum(R) and all(R[i]<=r['T'][i] for i in range(n)) and all(R[d-i]<=R[i] for i in range(n//2)) and r['lef'] and r['rain']<=n*M
        if dual:
            Y=dual_vectors(p); A=count_A(Y); D=degree(Y,[random.randint(-10**9,10**9) for _ in range(n)])
            ok&=sum(A)==r['rain'] and all(abs(D)<=a for a in A) and abs(D)<=M and all(degree(Y,[-x for x in Y[l][1]])==D for l in range(n))
            st['maxD']=max(st['maxD'],abs(D))
        st['bad']+=not ok; st['maxA']=max(st['maxA'],r['rain']); st['with_twin_edge']+=r['twin']>0; st['with_hidden']+=r['hidden']>0
    print(n,'bound',n*M,st,flush=True)
if __name__=="__main__":
    random.seed(12345)
    for n,c in [(2,200),(3,300),(4,300),(5,80),(6,12)]: run(n,c)
