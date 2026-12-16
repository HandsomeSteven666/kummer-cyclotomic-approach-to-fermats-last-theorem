"""Exact finite checks for the integer descent and its lost-prime criterion."""

from itertools import product
from math import gcd, isqrt


def check_real_inequality():
    # Compare p-th powers without taking floating-point roots.
    for p, x, y in product((3, 5, 7, 11, 37), range(1, 14), range(1, 14)):
        a, b = x**p, y**p
        v = a*a+a*b+b*b
        assert (a*b)+v == (a+b)**2
        assert v < (x*x+x*y+y*y)**p


def check_lost_prime_example():
    p, q, zeta = 37, 13691, 10164
    assert all(q % d for d in range(2, isqrt(q)+1))
    assert (q-1) % (2*p) == 0 and (q-1) % (p*p) == 0
    roots = {pow(zeta, i, q) for i in range(1, p)}
    assert pow(zeta, p, q)==1 and len(roots)==p-1 and 1 not in roots
    # Independent verification by enumerating powers and by the exponent test.
    powers = {pow(a, 2*p, q) for a in range(1, q)}
    for kappa in (1, p):
        for root in roots:
            value = (kappa*(root-1)) % q
            assert value not in powers and pow(value, (q-1)//(2*p), q) != 1


def check_unitary_normalization():
    for e1, e2 in product(range(1, 7), repeat=2):
        z = 3**e1*5**e2
        m = gcd(e1, e2)
        divisors = (1, 3**e1, 5**e2, z)
        roots = (1, 3**(e1//m), 5**(e2//m), 3**(e1//m)*5**(e2//m))
        assert all(t**m==n and gcd(n, z//n)==1 for n,t in zip(divisors, roots))
        for n,t in zip(divisors,roots):
            for successor, next_t in zip(divisors,roots):
                assert (successor**2<n**2)==(next_t<t)


if __name__ == "__main__":
    check_real_inequality()
    check_lost_prime_example()
    check_unitary_normalization()
    print("Checked integer inequalities, normalized unitary divisors, and all 72 residue tests.")
