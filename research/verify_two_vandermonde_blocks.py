"""Test the two ordinary sums in the signed triangle equations.

For small primes enumerate every subset of possible alternating columns.
For larger primes compute every full block, test the factorizations, and
compare with the unsplit evaluation matrix at all non-exceptional points.
"""
from flint import nmod_mat
from itertools import combinations
from math import comb

def lists(p,N):
    n=p-1
    lo=[(a,N-a) for a in range(1,N//2)]
    hi=[(a,N+n-a) for a in range(N+1,(N+n)//2)]
    assert all(0<a<b<p-1 for a,b in lo+hi)
    return lo,hi

def det_c(p,matrix):
    return int(nmod_mat(matrix,p).det()) if matrix else 1

def test(p,N,L,high):
    n=len(L)
    if not n:return
    M=N+(p-1)*high
    mat=[]
    lead=1
    for r in range(n):
        j=N+1+2*r if high else 3+2*r
        f=0 if high else comb(N,j)*pow(N,-1,p)
        mat.append([(comb(b,j)-comb(a,j)-f*(b-a))%p for a,b in L])
        fac=1
        for x in range(1,j+1):fac=fac*x%p
        lead=lead*(-2)*pow(fac,-1,p)%p
    # Extract monic linear and quadratic factors without square roots.
    center=M*pow(2,-1,p)%p
    nodes=[]
    for a,b in L:
        lead=lead*(a-center)%p
        if high:
            for x in range(N):lead=lead*(a-x)%p
        else:
            lead=lead*a*(a-N)%p
        y=(a-center)**2%p
        for z in nodes:lead=lead*(y-z)%p
        nodes.append(y)
    assert det_c(p,mat)==lead!=0,(p,N,L,high)

def displayed(p,N):
    # Use actual evaluations of the two kinds of columns.
    n=p-1
    lo,hi=lists(p,N)
    labels=list(range(2,p,2))
    labels.remove(N)
    k=labels
    X=range(1,p-1)
    d=[[((pow(x,h,p)-pow(x+1,h,p))-(pow(x,N,p)-pow(x+1,N,p)))%p
          for x in X] for h in k]
    v=[[(pow(x,a,p)*pow(x+1,b,p)-pow(x,b,p)*pow(x+1,a,p))%p
          for x in X] for a,b in lo+hi]
    assert nmod_mat(d,p).rank()==len(k)
    reduced=[row for h,row in zip(k,d) if
             h not in {N-2*j for j in range(1,len(lo)+1)}
             and h not in {n-2*j for j in range(len(hi))}]
    assert nmod_mat(reduced+v,p).rank()==len(k),(p,N)
    return len(k),len(lo),len(hi)

def excluded(p,J,E,O,H):
    # A support-only upper bound. J need not be a Bernoulli spectrum.
    n=p-1
    assert set(E)<=set(J) and set(O)<={(1-x)%n for x in J}
    D=J-set(E)
    assert all(d>2*H for d in D)
    assert not set(E).intersection(n-2*r for r in range(1,H))
    bad={(2-x)%n for x in J}|{2}
    bad|={(d-2*r)%n for r in range(H) for d in D}
    bad|={(e+2*r)%n for r in range(1,H+1) for e in E}
    A=set(E)|set(O)
    checked=0
    for N in range(2,p,2):
        lo,hi=lists(p,N)
        lo=[(a,b) for a,b in lo if {a,b}<=A]
        hi=[(a,b) for a,b in hi if {a,b}<=A]
        if max(len(lo),len(hi))>H:bad.add(N%n)
        if N%n in bad:continue
        k=[u for u in range(2,p,2) if u!=N and
           (u in E or (N-u)%n in D)]
        assert all(N-2*j not in k for j in range(1,len(lo)+1))
        assert all(n-2*j not in k for j in range(len(hi)))
        if k or lo or hi:
            X=range(1,p-1)
            rows=[[((pow(x,h,p)-pow(x+1,h,p))-(pow(x,N,p)-pow(x+1,N,p)))%p
                   for x in X] for h in k]
            rows+=[[(pow(x,a,p)*pow(x+1,b,p)-pow(x,b,p)*pow(x+1,a,p))%p
                   for x in X] for a,b in lo+hi]
            assert nmod_mat(rows,p).rank()==len(rows)
            checked+=1
    assert len(bad)<=len(J)*(1+H)+1+(comb(len(E),2)+comb(len(O),2))//(H+1)
    return checked

if __name__=='__main__':
    import random
    rng=random.Random(1729)
    nc=[0,0]
    stats=[0,0,0]
    weights=0
    for p in range(7,132,2):
        if any(p%i==0 for i in range(2,int(p**0.5)+1)):continue
        for N in range(2,p,2):
            for high,C in enumerate(lists(p,N)):
                sizes=range(1,len(C)+1) if p<=31 else [len(C)]
                for a in sizes:
                    if not a:continue
                    for B in combinations(C,a):
                        test(p,N,B,high)
                        nc[high]+=1
            stats=[x+y for x,y in zip(stats,displayed(p,N))]
            weights+=1
    print('weight blocks, dimensions and determinants',weights,stats,nc,flush=True)
    cases=ranktests=0
    for p in [31,43,59,71,79]:
        for H in [1,2,3,4]:
            for i in range(20):
                K=list(range(2+2*H,p-2*H+1,2))
                J=set(rng.sample(K,rng.randrange(1,len(K)//2+1)))
                E={x for x in J if rng.randrange(4)}
                O={(1-x)%(p-1) for x in J if rng.randrange(3)}
                ranktests+=excluded(p,J,E,O,H)
                cases+=1
    print('spectral tests, retained nonempty blocks',cases,ranktests)
