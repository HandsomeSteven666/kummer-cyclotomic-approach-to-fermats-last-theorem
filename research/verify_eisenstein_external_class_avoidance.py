"""Check the local congruences in the avoidance lemma, including r=2,3."""

from math import gcd
from itertools import combinations, product


def power_mod(pair, exponent, modulus):
    # (a,b) represents a-rho*b, with rho^2+rho+1=0.
    def multiply(x, y):
        a, b = x
        c, d = y
        return ((a*c-b*d) % modulus, (a*d+b*c+b*d) % modulus)

    result = (1, 0)
    while exponent:
        if exponent % 2:
            result = multiply(result, pair)
        pair = multiply(pair, pair)
        exponent //= 2
    return result


def valuation(n, r):
    assert n
    v = 0
    while n % r == 0:
        n //= r
        v += 1
    return v


def check():
    count = 0
    branches = set()
    for p in [5, 7, 11]:
        for r in [2, 3, 5, 7, 11, 13, 23]:
            if r == p:
                continue
            for k in range(2 if r == 2 else 1, p+2):
                modulus = r**(k+p+1)
                kappa = power_mod((r+1, r**k), p, modulus)
                e0, f0 = kappa
                assert valuation(f0, r) == k
                for d in [p, 2*p, 3*p]:
                    e = -k % p
                    equal = k+e == d
                    if equal:
                        e += 1
                    unit = pow(f0//r**k, -1, r) if k+e < d else 1
                    n = r**e * unit
                    en, fn = power_mod(kappa, n, modulus)
                    assert valuation(fn, r) == k+e
                    assert (fn//r**(k+e) - unit*pow(e0,n-1,r)*(f0//r**k)) % r == 0
                    norm = (en*en+en*fn+fn*fn) % modulus
                    abc = (-r**d-1, 1, r**d)
                    new = [((en*a-fn*abc[i-1])*pow(norm, -1, modulus)) % modulus
                           for i, a in enumerate(abc)]
                    assert sum(new) % modulus == 0
                    assert valuation(new[2], r) == min(d,k+e)
                    for x in new:
                        v = valuation(x, r)
                        assert v % p == 0
                        assert pow(x//r**v, (r-1)//gcd(r-1,p), r) == 1
                    branches.add((k+e < d, equal))
                    count += 1
    assert len(branches) == 3
    return count


def check_exact_collisions():
    from sympy import factorint, integer_nthroot
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.domains import GF

    def multiply(x, y):
        a, b = x
        c, d = y
        return a*c-b*d, a*d+b*c+b*d

    def eisenstein(a, b):
        x = (1, 0)
        for z, multiplicity in [((2, 1), a), ((3, 1), b)]:
            for _ in range(multiplicity):
                x = multiply(x, z)
        return x

    def coordinate_product(x):
        a, b = x
        return abs(a*b*(a+b))

    masks = [ab for ab in product(range(3), range(2)) if any(ab)]
    divisors = [eisenstein(5*a, 5*b) for a, b in masks]
    successors = [coordinate_product(eisenstein(11-5*a, 6-5*b)) for a,b in masks]
    primes = set()
    for i, j in combinations(range(len(masks)), 2):
        a, b = divisors[j]
        u, v = multiply(divisors[i], (a+b, -b))
        denominator = gcd(u, v)
        x = coordinate_product((u//denominator, v//denominator))
        assert x
        assert gcd(successors[i], successors[j]) == gcd(successors[i], x)
        primes.update(factorint(x))
    factored = [factorint(x) for x in successors]
    full = set().union(*factored)

    def rank(rows, indices):
        if not rows or not indices:
            return 0
        values = [[factored[i].get(q, 0) for i in indices] for q in rows]
        return DomainMatrix.from_list(values, GF(5)).rank()

    leftover_powers = []
    for i, x in enumerate(successors):
        for q in primes:
            while x % q == 0:
                x //= q
        if integer_nthroot(x, 5)[1]:
            leftover_powers.append(i)
    n = len(factored)
    assert rank(full, list(range(n))) == n-len(leftover_powers)+rank(primes, leftover_powers)
    return n*(n-1)//2, rank(full, list(range(n)))


if __name__ == "__main__":
    print("Local choices with all three coordinates p-th powers:", check())
    print("Exact pairwise gcds and direct valuation rank:", check_exact_collisions())
