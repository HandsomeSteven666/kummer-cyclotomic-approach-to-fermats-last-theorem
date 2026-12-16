"""Check the full radical trace through multiplication matrices and Faulhaber."""

from math import comb

from flint import nmod_poly
from sympy import bernoulli, primerange


def residue(r, p):
    a,b=r.as_numer_denom()
    return int(a)*pow(int(b),-1,p)%p


def check_coeffs(p,u,v):
    bern=[residue(bernoulli(k),p) for k in range(2,p-2,2)]
    weights=[sum((-1)**r*comb(v,r)*comb(u+r+1,k)*pow(u+r+1,-1,p)
                 for r in range(v+1) if k<=u+r) % p
             for k in [0]+list(range(2,p-2,2))]
    if v==1:
        assert all((w+comb(p-3,k-2)*pow(k,-1,p))%p==0
                   for k,w in zip(range(2,p-2,2),weights[1:]))
    c=[0]+[sum(pow(a,u,p)*pow(j-a,v,p) for a in range(1,j))%p for j in range(1,p)]
    for j in range(1,p):
        predicted = weights[0]+sum(h*b*pow(j,-k,p)
            for k,h,b in zip(range(2,p-2,2),weights[1:],bern))
        assert (c[j]-predicted)%p==0
    return c


def check_matrix_trace(c,p,n,t):
    x=nmod_poly([0,1],p)
    modulus=x**n-t
    den=(1-x**p)%modulus
    unit,inverse,_=den.xgcd(modulus)
    assert unit.is_one()
    kernel=nmod_poly(c,p)*inverse%modulus
    # Trace of multiplication on the monomial basis of F_p[X]/(X^n-t).
    trace=0
    column=kernel
    for i in range(n):
        trace+=int(column[i])
        column=column*x % modulus
    result=n*sum(c[n*b%p]*pow(t,b,p) for b in range(1,p))*pow(1-t,-1,p)
    assert (trace-result)%p==0


if __name__=="__main__":
    weights=0
    traces=0
    for prime in primerange(7,80):
        p=int(prime)
        for u in range(1,p-2):
            v=p-2-u
            c=check_coeffs(p,u,v)
            weights+=1
            if p<20:
                for n in range(1,p):
                    for t in range(2,min(5,p)):
                        check_matrix_trace(c,p,n,t)
                        traces+=1
    print("Faulhaber rows:",weights,"multiplication-matrix traces:",traces)
