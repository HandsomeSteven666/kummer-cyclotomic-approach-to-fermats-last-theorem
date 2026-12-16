"""Checks for the signed cochains at auxiliary primes q=-1 mod p.

Uses python-flint.  The tests do not assume any small prime supports
a Fermat point.  The three columns in a census correspond to an
ordinary side with unit wild denominator, a central Case II side,
and a noncentral Case II side.
"""
from flint import fq_default_ctx,fmpz_mod_poly_ctx,nmod_mat
from math import comb

class Local:
    def __init__(self,p,q):
        assert (q+1)%p==0 and (q+1)%(p*p)
        self.p,self.q=p,q
        K=fq_default_ctx(q,2,'z',fq_type='FQ_NMOD')
        for k in range(1,q):
            v=(K.gen()+k)**((q*q-1)//p)
            if v!=1:break
        h=(v+1/v).to_list()[0]
        self.F=fq_default_ctx(modulus=fmpz_mod_poly_ctx(q)([1]+[0]*(p-1)+[-h]+[0]*(p-1)+[1]),fq_type='FQ_NMOD')
        self.U=self.F.gen()
        self.z=self.U**p
        assert self.U**(p*p)==1 and self.z!=1
        self.Z=[self.z**i for i in range(p)]
        self.N=(q*q-1)//p
        self.ip=pow(p,-1,self.N)
        self.eps=pow(self.N,-1,p)
        self.dlog={z:i for i,z in enumerate(self.Z)}
    def chi(self,a):
        return self.dlog[a**self.N]
    def root(self,a):
        b=self.eps*self.chi(a)%self.p
        y=self.U**b*(a/self.Z[b])**self.ip
        assert y**self.p==a
        return y
    def pair(self,u,v,y,w):
        p=self.p
        a=u/v
        assert y**p==a and w**p==1-a
        t=self.chi(a)
        s=self.chi(1-a)
        prod=self.F(1)
        d=self.F(1)
        for j,z in enumerate(self.Z):
            r=1-z*y
            if j<t:prod*=r
            d*=r**j
        val=self.dlog[prod/(d**self.N*w**t)]
        return (val-s*t*((p+1)//2))%p
    def values(self,r,signed=True):
        p,q,F=self.p,self.q,self.F
        if signed:
            return [(1/(1-z)-r)/p for z in self.Z[1:]]
        return [(1+r/(1-z)/(1-1/z)) for z in self.Z[1:(p+1)//2]]
    def table(self,u,shift=None):
        p,q=self.p,self.q
        Y=[self.root(v) for v in u]
        if shift:
            Y=[x*self.Z[h] for x,h in zip(Y,shift)]
        s=[self.chi(v) for v in u]
        a=[]
        for i,x in enumerate(u):
            row=[]
            for j,y in enumerate(u):
                if i==j:row.append(0);continue
                row.append(self.pair(x,y,Y[i]/Y[j],self.root(y-x)/Y[j]))
            a.append(row)
        return s,a
def transform(p,M):
    n=p-1
    U=nmod_mat([[pow(i,-k,p) for i in range(1,p)] for k in range(n)],p)
    return (U*nmod_mat(M,p)*U.transpose()).tolist()


from flint import fmpq


def spectral_weights(p,x):
    n=p-1
    return {a:-sum(k*pow(i,-a,p) for i,k in enumerate(x,1))%p for a in range(n)}

def bern(p):
    B={k:fmpq.bernoulli(k) for k in range(2,p-1,2)}
    return {k:int(b.p)*pow(int(b.q),-1,p)%p for k,b in B.items()}

def factors(p,B,x):
    # Cumulants K_i(r), K_1=r and K_{i+1}=r(1-r) K_i'.
    a=[0,1]
    t={}
    for i in range(2,p-1):
        a=[(j*(a[j] if j<i else 0)-(j-1)*a[j-1])%p if j else 0
           for j in range(i+1)]
        if i%2==0 and B[i]:
            k=sum(c*pow(x,j,p) for j,c in enumerate(a))%p
            t[i]=(i*k*pow(B[i],-1,p)-1)%p
    return t

def verify_columns(p,T,E,N,alpha=None):
    # E irregular. Test with the entire allowed odd support as a relaxation.
    n=p-1
    O={(1-k)%n for k in E}
    if alpha is not None:O.add(1)
    pairs=[(a,(N-a)%n) for a in range(n) if a<(N-a)%n]
    pairs=[(a,b) for a,b in pairs if a not in O and b not in O]
    R=range(len(pairs))
    rows=[]
    def P(a,b):
        f=lambda i:(-1)**i*comb(b,i)%p if 0<i<b else 0
        return [(f(j)-f(i))%p for i,j in pairs]
    def W(a,b):
        return [int(a==i and b==j)-int(a==j and b==i) for i,j in pairs]
    for a in range(2,n,2):
        b=(N-a)%n
        if not b:continue
        if alpha is None:
            if a in E: rows.append(P(a,b))
            if a<b and a in E and b in E:rows.append(W(a,b))
        elif a in E:
            if b in E:
                rows.append(P(a,b))
                if a<b:rows.append(W(a,b))
            else:
                rows.append([(u-alpha[b]*w)%p for u,w in zip(P(a,b),W(a,b))])
                rows.append([u*alpha[b]%p for u in P(b,a)])
        elif b not in E and a<b:
            rows.append([(alpha[a]*u-alpha[b]*v-alpha[a]*alpha[b]*w)%p
                           for u,v,w in zip(P(a,b),P(b,a),W(a,b))])
    C=[int(T[i][j]) for i,j in pairs]
    A=nmod_mat(len(rows),len(R),sum(rows,[]),p)
    return A.rank()==nmod_mat(len(rows)+1,len(R),sum(rows,[])+C,p).rank()

def flag(p,B,T,alpha):
    n=p-1
    E={k for k in B if B[k]==0}
    return [N for N in range(0,n,2)
            if (2-N)%n not in E and (N!=2 or alpha is None)
            and not verify_columns(p,T,E,N,alpha)]

def census(p,q):
    L=Local(p,q)
    B=bern(p)
    E={k for k in B if not B[k]}
    O={(1-i)%(p-1) for i in E}
    n=p-1
    R=range(n)
    prior=[[],[],[]]
    coupled=[[],[],[]]
    small=[[],[],[]]
    inactive=[]
    shifts=count=0
    for r in range(q):
        u=L.values(r)
        s,M=L.table(u)
        assert all(M[i][j]==(-M[j][i])%p for i in R for j in R)
        count+=n*(n-1)
        if r in [0,2,(q+1)//2]:
            shift=[(i**4+3*i+2)%p for i in R]
            _,M1=L.table(u,shift)
            assert all((M1[i][j]-M[i][j]-shift[j]*s[i]+shift[i]*s[j])%p==0 for i in R for j in R)
            shifts+=n*(n-1)
        f=spectral_weights(p,s)
        assert all(not f[k] for k in range(0,n,2))
        k=int((f[1]*L.eps+pow(2,-1,p))%p)
        T=transform(p,M)
        base=flag(p,B,T,factors(p,B,k))
        raw=flag(p,B,T,None)
        if r in [0,1]:
            assert k==r and not base
        ordinary=all(i==1 or i in O or not f[i] for i in R)
        for a,valid,bad in [(0,k not in (0,1),base),(1,k==pow(2,-1,p),raw),(2,k in (0,1),base)]:
            if valid and ordinary:
                prior[a].append(r)
                if not bad: coupled[a].append(r)
            if valid and not bad:small[a].append(r)
        if not raw:inactive.append(r)
    print("p,q",p,q,"prior",prior,"both",coupled,"2nd+linear weight",small,"central matrix alone",inactive,flush=True)
    return count,shifts

if __name__=="__main__":
    R=[census(p,q) for p,q in [(7,13),(11,43),(13,103),(17,67),(19,37),(23,137),(31,61),(37,73)]]
    print("pairs, shifts",tuple(map(sum,zip(*R))))
