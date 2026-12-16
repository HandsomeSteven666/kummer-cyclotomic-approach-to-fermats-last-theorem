"""Finite checks for the affine norm identities and the three-character primes."""
from collections import Counter
from itertools import product

from sympy import cyclotomic_poly, divisors, factorint, isprime, n_order, primerange, primitive_root


def norm_operators():
    checked = 0
    for p in primerange(5,104):
        counts = Counter()
        g = int(primitive_root(p))
        for a in range(1,p):
            for i in range(p):
                counts[a,(1-a)*i%p] += 1
        for a,b in product(range(1,p),range(p)):
            expected = p*int(a==1 and b==0) + 1-int(a==1)
            assert counts[a,b] == expected
            checked += 1
        for d in divisors(p-1):
            h = (p-1)//d
            H = [pow(g,d*j,p) for j in range(h)]
            orbits = {tuple(sorted(i*a%p for a in H)) for i in range(1,p)}
            assert len(orbits)==d and all(len(T)==h for T in orbits)
            for m in [2,4,8,9,25]:
                if p % min(factorint(m))==0:
                    continue
                xs = [(i*i+3*i+11)%m for i in range(p)]
                ys = [(p*x-sum(xs))%m for x in xs]
                assert [(pow(p,-1,m)*(y-ys[0]))%m for y in ys] == [
                    (x-xs[0])%m for x in xs]
                vals = {T:(T[0]+3)%m for T in orbits}
                rep = {i:vals[T] for T in orbits for i in T}
                rep[0] = 0
                assert all(rep[a*i%p]==rep[i] for a in H for i in range(p))
                checked += 1
    return checked


def witnesses():
    good = []
    for q in primerange(7,1000001):
        if q%168!=83:
            continue
        p = max(factorint(q+1))
        if p*p<=36*q:
            continue
        assert q%(21*p)==21*p-1 and pow(2,(q-1)//2,q)==q-1
        for b in [2,3,5,7,11]:
            abc = [1,b,(-1-b)%q]
            if len(set(abc))!=3:
                continue
            vals = [(4*abc[0]*abc[1]*abc[2]*pow(x,-3,q))%q for x in abc]
            assert len(set(vals))==3 and all(t not in [1,q-1] for t in vals)
            assert all((s*t)%q!=1 for i,s in enumerate(vals) for t in vals[i+1:])
        good.append((p,q))
    return len(good),len({p for p,q in good}),min(good,key=lambda x:x[0])


def different_relation_support():
    p = 1093
    e = int(n_order(2, p))
    support = (4733, 8861085190774909, 556338525912325157)
    assert e == 364
    assert all(isprime(r) and pow(2, p, r) == 2 for r in support)
    norm = int(cyclotomic_poly(e, 2))
    assert norm == p**2 * support[0] * support[1] * support[2]
    return e, support


if __name__ == "__main__":
    print("Affine norm and coordinate identities:",norm_operators())
    print("Verified q, distinct p, smallest (p,q):",witnesses())
    print("Support of the different relation for p=1093:", different_relation_support())
