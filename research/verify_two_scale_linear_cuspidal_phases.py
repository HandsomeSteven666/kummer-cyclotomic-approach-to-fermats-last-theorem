"""Integer checks for the orbit counts, interpolation degrees, and boundary s=4."""

from fractions import Fraction
from itertools import product
from math import gcd, prod

from sympy import bernoulli, divisors, mobius, primerange


def scales(p):
    # s is the greatest q satisfying p^(5q+20) <= (5/2)^(p-1).
    left = 2**(p-1) * p**20
    right = 5**(p-1)
    s = 0
    while left * p**5 <= right:
        s += 1
        left *= p**5
    return s


def interpolation_check(p, s):
    m, n = (p-1)//2, p**(s+1)
    L = p**3
    large_degree = n*p
    D = (s+1)*m*m + m
    r = large_degree*(L+1-D)-1
    assert 10*(D+1) < L
    assert 8*large_degree*(L+1) <= 9*r
    assert 3*s+15 < 5*s+19
    loss = Fraction(9*(m+1), 8*p) + Fraction(1, p*p) + Fraction(3, p**(4*s+18))
    assert loss < Fraction(3, 5)


def free_count(p, weights):
    m = (p-1)//2
    return sum(int(mobius(d)) * p**sum(k//2 % d == 0 for k in weights)
               for d in divisors(m)) // m


def enumerate_orbits(p, weights):
    unseen = set(product(range(p), repeat=len(weights)))
    free = 0
    while unseen:
        v = next(iter(unseen))
        orbit = {tuple(x*pow(a, k, p) % p for x, k in zip(v, weights))
                 for a in range(1, p)}
        unseen.difference_update(orbit)
        if len(orbit) == (p-1)//2:
            free += 1
    assert free_count(p, weights) == free


if __name__ == "__main__":
    first = [p for p in primerange(257, 282) if scales(p) == 4]
    assert first == [257, 263, 269, 271, 277] and scales(281) == 5
    assert prod((11, 131, 593)) == 854513
    for p in first:
        weights = (2, 4, 14, 22) if p == 271 else (2, 10, 14, 22)
        m = (p-1)//2
        assert all(gcd(k//2, m) == 1 and int(bernoulli(k).p) % p for k in weights)
        assert free_count(p, weights) == 2*(p**3+p*p+p+1)
    assert 2*(257**3+257**2+257+1) == 34081800
    for p, weights in ((7, (2, 4)), (13, (2, 4, 6)), (17, (4, 8, 10))):
        enumerate_orbits(p, weights)
    for p in primerange(257, 1001):
        interpolation_check(p, scales(p))
    print("Verified interpolation margins, free orbits, wild exponent and s=4 boundary.")
