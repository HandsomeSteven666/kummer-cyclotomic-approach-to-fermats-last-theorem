"""Character counts, low finite models of the two translation rows and W distribution."""

from fractions import Fraction
from math import gcd, lcm

import numpy as np
from flint import fmpq_mat
from sympy import divisors, primerange, totient


def coset_rank(modulus, denominators):
    rows=[[int(i%n==j) for i in range(modulus)]
          for n in denominators for j in range(n)]
    expected=sum(int(totient(d)) for d in set().union(*(set(divisors(n)) for n in denominators)))
    assert fmpq_mat(rows).rank()==expected


def check_parity_formula(modulus):
    # Any real even g with negative nontrivial Fourier spectrum tests the exact
    # parity transforms.  A rational representative avoids logarithm tolerances.
    # g = -delta_0 + mean(delta_0), invariant even; perturb by two shifts.
    # The eigenvalues of the perturbations stay between -7 and -1.
    a=next(i for i in range(3,modulus,2) if gcd(i,modulus)==1 and i%8 in (3,5))
    h=modulus//2
    g=[Fraction(6,modulus) for _ in range(modulus)]
    g[0]-=4
    g[1]-=1
    g[-1]-=1
    matrix=[[g[(j+b)%modulus] for j in range(modulus)] for b in range(0,modulus,2)]
    matrix += [[g[(a*j+b)%modulus] for j in range(modulus)] for b in range(1,modulus,2)]
    exact=fmpq_mat([[str(z) for z in row] for row in matrix])
    assert exact.rank()==modulus-1
    e=np.arange(modulus,dtype=float)**2
    spectral_e=np.fft.fft(e)
    spectral_g=np.fft.fft(np.array(g,dtype=float))
    for parity,action in ((0,1),(1,a)):
        vals=np.array([sum(e[j]*float(g[(action*j+b)%modulus]) for j in range(modulus))
                       for b in range(parity,modulus,2)])
        target=np.fft.fft(vals)
        for k in range(h):
            expected=(spectral_e[(-action*k)%modulus]*spectral_g[k]+
                      (-1)**parity*spectral_e[(-action*(k+h))%modulus]*spectral_g[k+h])
            expected*=np.exp(2j*np.pi*k*parity/modulus)/2
            assert abs(target[k]-expected)<1e-7


def check_distribution():
    total=0
    for prime in primerange(7,80):
        p=int(prime)
        for y in range(2,p):
            for n in range(1,min(10,p)):
                t=pow(y,n,p)
                if t==1:
                    continue
                # D^(p-2)(exp(jX)/(1-t exp(nX))) by finite p-term expansion.
                w=[sum(pow(t,a,p)*pow((j+n*a)%p,p-2,p) for a in range(p))*
                   pow(1-t,-1,p)%p for j in range(n)]
                log=sum(pow(y,a,p)*pow(a,-1,p) for a in range(1,p)) % p
                assert ((1-y)*sum(pow(y,j,p)*v for j,v in enumerate(w))-log)%p==0
                total+=1
    return total


if __name__=="__main__":
    assert lcm(*range(1,46))==9419588158802421600
    assert sum(totient(i) for i in range(1,46))==628
    for modulus in (12,24,40,60,120):
        coset_rank(modulus, [n for n in divisors(modulus) if n<=18])
    for modulus in (8,16,24,40,56):
        check_parity_formula(modulus)
    print("rank 628 / 627; exact coset ranks and half-translation ranks checked")
    print("finite W-distribution identities:",check_distribution())
