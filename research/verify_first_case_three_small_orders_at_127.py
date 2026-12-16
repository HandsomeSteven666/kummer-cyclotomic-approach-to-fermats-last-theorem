"""Certified elimination for three orders in the Pollaczek window at 127."""

from functools import cache
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm, prod

from flint import fmpz, fmpz_poly


ORDERS = sorted((set(range(2,31)) | {32} | {d for d in range(1,127) if 126 % d == 0}) - {1,6})


@cache
def is_prime_by_trial(n):
    return n >= 2 and all(n % d for d in range(2,isqrt(n)+1))


@cache
def certified_factors(n):
    # Factoring proposes divisors; trial division and the entire product certify them.
    proposals = [(int(p),int(w)) for p,w in fmpz(n).factor()]
    assert all(w>0 and is_prime_by_trial(p) for p,w in proposals)
    assert prod(p**w for p,w in proposals)==n
    return tuple(p for p,_ in proposals)


def exact_order(x,n,p):
    return pow(x,n,p)==1 and all(pow(x,n//d,p)!=1 for d in certified_factors(n))


def qualifying_roots(p,u,v,w):
    for base in range(1,p):
        root = pow(base,(p-1)//u,p)
        if exact_order(root,u,p):
            break
    else:
        raise AssertionError("the split order-u subgroup has no generator")
    assert exact_order(root,u,p)
    values = set()
    for i in range(1,u):
        if gcd(i,u)!=1:
            continue
        t = pow(root,i,p)
        if (t*t-t+1)%p == 0 or not exact_order((1-t)%p,v,p):
            continue
        if exact_order(t*pow(t-1,-1,p)%p,w,p):
            values.add(t)
    return values


def verify():
    x = fmpz_poly([0,1])
    A = {n:fmpz_poly.cyclotomic(n) for n in ORDERS}
    B = {n:f(1-x) for n,f in A.items()}
    C = {n:sum(int(a)*x**i*(x-1)**(f.degree()-i) for i,a in enumerate(f))
         for n,f in A.items()}
    pairs = {(u,v):abs(int(A[u].resultant(B[v])))
             for u,v in combinations_with_replacement(ORDERS,2)}
    assert len(pairs)==528 and min(pairs.values())>=1
    common, all_primes, candidates, realized, general = set(),set(),set(),set(),set()
    total = pair_pass = coupled_pass = prime_triples = 0
    for u,v,w in combinations_with_replacement(ORDERS,3):
        total += 1
        divisor = gcd(pairs[u,v],pairs[u,w],pairs[v,w])
        if divisor==1:
            continue
        pair_pass += 1
        for j in (1,2,3):
            divisor = gcd(divisor,int(A[u].resultant(B[v]+j*C[w])))
            if divisor==1:
                break
        if divisor==1:
            continue
        coupled_pass += 1
        common.add(divisor)
        for p in certified_factors(divisor):
            all_primes.add(p)
            if (p-1)%lcm(u,v,w):
                continue
            prime_triples += 1
            candidates.add(p)
            roots = qualifying_roots(p,u,v,w)
            if roots:
                realized.add(p)
            if roots-{2%p,(-1)%p,pow(2,-1,p)}:
                general.add(p)
    assert (total,pair_pass,coupled_pass,len(common))==(5984,263,141,104)
    assert (len(all_primes),len(candidates),prime_triples)==(107,104,169)
    assert max(candidates)==max(all_primes)==77158673929
    assert all(pow(2,p-1,p*p)!=1 for p in candidates)
    assert (len(realized),len(general),max(general))==(103,79,550554229)
    for p,u,v,w,t,quotient in ((550554229,3,63,126,177148,433673661),
                                (77158673929,2,126,126,77158673928,66137903649)):
        assert qualifying_roots(p,u,v,w)=={t}
        assert (pow(2,p-1,p*p)-1)//p==quotient
    print("triples / pair gcds / coupled gcds / distinct coupled gcds:",
          total,pair_pass,coupled_pass,len(common))
    print("certified primes / congruence primes / prime-triples:",
          len(all_primes),len(candidates),prime_triples)
    print("actual primes outside the quadratic orbit / outside both special orbits:",
          len(realized),len(general))
    print("largest candidate / realized / noncollision prime:",
          max(candidates),max(realized),max(general))
    print("base-two Wieferich candidates: 0")
    print("candidate primes:",sorted(candidates))


if __name__=="__main__":
    verify()
