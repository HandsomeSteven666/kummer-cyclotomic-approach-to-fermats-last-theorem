"""Independent finite calculations for the three pure-field coordinate norms."""

from functools import cache
from itertools import combinations
from math import gcd

from flint import nmod_poly
from sympy import primitive_root


def valuation(n, p):
    assert n != 0
    result = 0
    while n % p == 0:
        n //= p
        result += 1
    return result


@cache
def residue_factors(p, q, u, unit):
    polynomial = nmod_poly([-unit] + [0] * (p**u - 1) + [1], q)
    _, factors = polynomial.factor()
    assert sum(f.degree() * m for f, m in factors) == p**u
    assert all(m == 1 for _, m in factors)
    return [(f.degree(), (-1)**f.degree() * int(f[0]) % q) for f, _ in factors]


@cache
def residue_logs(q):
    g = int(primitive_root(q))
    return {pow(g, j, q): j for j in range(q-1)}


def unit_norm_index(p, q, n, w, epsilon):
    # Form the entire group of valuation-zero products by its two-row minors.
    s = valuation(w, p)
    u = min(n, s)
    factors = residue_factors(p, q, u, epsilon % q)
    degrees = [f for f, _ in factors]
    common = gcd(*degrees)
    terms = [(f // common, residue_logs(q)[value]) for f, value in factors]
    minors = [f*r2-f2*r for (f,r), (f2,r2) in combinations(terms, 2)]
    return gcd(p**(n-u), q-1, *minors)


def check_norm_kernels():
    # Frobenius factorization and residue indices, compared with linear algebra.
    comparisons = 0
    for p, primes in [(5,(151,601,751)), (7,(883,1471)), (11,(727,1453))]:
        for q in primes:
            assert (q-1) % (3*p**2) == 0
            nu = valuation(q-1,p)
            g = int(primitive_root(q))
            rho, z = pow(g,(q-1)//3,q), pow(g,(q-1)//p,q)
            for s in range(3):
                w = 2*p**s
                for exponent in (0,1,p,p**2):
                    original_unit = pow(g,exponent,q)
                    qualifies = s == 0 or exponent % p != 0
                    for n in range(1,s+nu+2):
                        for denominator in (1,g):
                            epsilon = original_unit * pow(denominator,-2*p,q) % q
                            index = unit_norm_index(p,q,n,w,epsilon)
                            for X,Y in ((0,1),(1,0),(1,1),(2,1)):
                                left = rho * pow(z,X,q) % q
                                right = rho * pow(z,Y,q) % q
                                for u in range(p):
                                    for v in range(p):
                                        t = pow(left,u,q)*pow(right,v,q) % q
                                        is_norm = pow(t,(q-1)//index,q) == 1
                                        assert is_norm == (not qualifies or n < s+nu or
                                                           (u*X+v*Y) % p == 0)
                                        comparisons += 1
            # If a local rational root was removed at a coordinate prime, the
            # remaining unramified factor degrees determine the valuation norm.
            for t in range(1, nu+1):
                delta = pow(g,(q-1)//p**t,q)
                for h in (1,2):
                    factors = residue_factors(p,q,h,delta)
                    assert {f for f,_ in factors} == {p**max(0,h+t-nu)}
    return comparisons


def lift_cube_root(q, rho, precision):
    root = rho
    for power in range(1,precision):
        modulus = q**power
        error = (root*root+root+1)//modulus
        root += modulus*(-error * pow(2*root+1,-1,q) % q)
    assert (root*root+root+1) % q**precision == 0
    return root


def check_leading_digits():
    count = 0
    for p,q in ((5,151),(7,883),(11,727),(13,2029)):
        assert (q-1) % (3*p**2) == 0
        rho = pow(int(primitive_root(q)),(q-1)//3,q)
        for w in (1,2,p):
            for root0 in (rho,pow(rho,2,q)):
                root = lift_cube_root(q,root0,w+1)
                for digit in (1,2):
                    l = 3
                    j = l*(root+digit*q**w)
                    f = j*j+j*l+l*l
                    V = j**(2*p)+(j*l)**p+l**(2*p)
                    assert valuation(f,q) == valuation(V,q) == w
                    sign = 1 if p % 3 == 1 else -1
                    assert (V//q**w-sign*p*(j*l)**(p-1)*(f//q**w)) % q == 0
                    i = j = 2
                    l = 2 + digit*q**w
                    factor = i*i-j*l
                    V = i**(2*p)-(j*l)**p
                    assert valuation(factor,q) == valuation(V,q) == w
                    assert (V//q**w-p*(j*l)**(p-1)*(factor//q**w)) % q == 0
                    count += 2
    return count


if __name__ == "__main__":
    print("Coordinate exponent pairs checked by independent binomial factorizations:",
          check_norm_kernels())
    print("Exact axis and midpoint leading-digit comparisons:", check_leading_digits())
