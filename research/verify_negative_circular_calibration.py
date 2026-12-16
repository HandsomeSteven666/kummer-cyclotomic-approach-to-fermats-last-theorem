"""Check the triangular identities and calibrated columns in both cases.

Requires python-flint. The pair functions come from verify_signed_ideal_cochains.
All ranks and changes of roots use exact arithmetic.
"""
from flint import nmod_mat
from math import comb
from verify_signed_ideal_cochains import Local,transform,bern

def pairsum(p,N,par=None,nonzero=False):
    n=p-1
    return [(i,(N-i)%n) for i in range(int(nonzero),n)
            if (par is None or i%2==par) and i<(N-i)%n]

def P(p,a,b,rows):
    f=lambda k:(-1)**k*comb(b,k)%p if 0<k<b else 0
    return [(f(j)-f(i))%p for i,j in rows]

def V(p,a,b,rows):
    return [(int(a==i and b==j)-int(a==j and b==i))%p for i,j in rows]

def column(p,a,b,rows,u,v,l,r):
    return [((u*r)*x-(v*l)*y-(u*v)*z)%p for x,y,z in zip(
        P(p,a,b,rows),P(p,b,a,rows),V(p,a,b,rows))]

def calibration(p,N,T=None):
    g=(p-1)//2
    rows=pairsum(p,N)
    assert len(rows)==g-1
    inputs=pairsum(p,N,0,True)
    C=[column(p,a,b,rows,-1,-1,1,1) for a,b in inputs]
    A=nmod_mat(len(C),len(rows),sum(C,[]),p)
    r=A.rank()
    expected=(g-2)//3+int(g%3==0 and N%3==0)
    assert r==expected,(p,N,r,expected)
    assert 6*(len(inputs)-r)<=g+6
    if T is not None:
        Tcol=[int(T[i][j]) for i,j in rows]
        return nmod_mat(len(C)+1,len(rows),sum(C,[])+Tcol,p).rank()==r
    return len(C),r

def check_pairs(p,N):
    rows=pairsum(p,N)
    samples=0
    for a,b in pairsum(p,N,0,True):
        u,v,l,r=(a+1)%p,(b+2)%p,a%3,b%3
        if not u*l or not v*r:l,r=1-l,1-r
        val=column(p,a,b,rows,u,v,l,r)
        for i,j in [(2,1),(p-1,2),(p//2,3),(1,1)]:
            P1=lambda a,b:(pow(i,a,p)-pow(j,a,p))*(pow(i-j,b,p)-pow(i,b,p)-pow(j,b,p))
            V1=lambda a,b:pow(i,a,p)*pow(j,b,p)-pow(i,b,p)*pow(j,a,p)
            direct=(u*r*P1(a,b)-v*l*P1(b,a)-u*v*V1(a,b))%p
            assert sum(c*V1(x,y) for c,(x,y) in zip(val,rows))%p==direct
            assert (-P1(a,b)+P1(b,a)-V1(a,b))%p==(
                V1(a,b)+pow(j,a,p)*pow(i-j,b,p)-pow(j,b,p)*pow(i-j,a,p)
                +pow(i-j,a,p)*pow(i,b,p)-pow(i-j,b,p)*pow(i,a,p))%p
            samples+=1
    return samples

def check_root_choices(p,q):
    L=Local(p,q)
    z=L.z
    n=p-1
    g=n//2
    a=[(-i*pow(2,-1,p))%p for i in range(1,p)]
    ell=[p*zi*(1-L.Z[i]) for i,zi in enumerate([L.Z[j] for j in a],1)]
    assert all(ell[-i]==-ell[i-1] for i in range(1,p))
    assert all(not L.chi(x) for x in ell)
    W=[L.root(x) for x in ell]
    Z2=[L.U**((-pow(i,p,p*p)*pow(2,-1,p*p))%(p*p)) for i in range(1,p)]
    Y=[t/w for t,w in zip(Z2,W)]
    u=L.values(0)
    Y1=[t*L.Z[(k*k+4*k+17)%p] for k,t in enumerate(Y,1)]
    matrices=[]
    for R in (Y,Y1):
        assert all(t**p==b for t,b in zip(R,u))
        M=[[L.pair(x,y,R[i]/R[j],L.root(y-x)/R[j])
            if i!=j else 0 for j,y in enumerate(u)] for i,x in enumerate(u)]
        matrices.append(M)
    assert all((matrices[0][i][j]+matrices[0][-i-1][-j-1]-matrices[1][i][j]
                -matrices[1][-i-1][-j-1])%p==0 for i in range(n) for j in range(n))
    T=transform(p,matrices[0])
    B=bern(p)
    E={i for i in B if not B[i]}
    bad={N for N in range(0,n,2) if not calibration(p,N,T)}
    assert bad<={2}|{(2-k)%n for k in E},(p,bad)
    print('p,q',p,q,'exceptional failed weights',sorted(bad),flush=True)
    return n*(n-1),g

if __name__=='__main__':
    n=edges=ranks=samples=0
    for p in range(7,202,2):
        if any(p%i==0 for i in range(2,int(p**0.5)+1)):continue
        for N in range(0,p-1,2):
            c,r=calibration(p,N)
            n+=1
            edges+=c
            ranks+=r
            if p<=101: samples+=check_pairs(p,N)
    print('weights, columns, ranks, evaluations',n,edges,ranks,samples,flush=True)
    R=[check_root_choices(p,q) for p,q in [(7,13),(11,43),(13,103),(17,67),(19,37),(23,137),(31,61),(37,73)]]
    print('shifts and calibrated weights',tuple(map(sum,zip(*R))))
