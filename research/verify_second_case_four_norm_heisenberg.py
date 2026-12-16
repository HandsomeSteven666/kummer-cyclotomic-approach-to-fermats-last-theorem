"""Arithmetic checks for the reflected endpoints and the Heisenberg factor."""

from itertools import product
from math import gcd, lcm

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import cyclotomic_poly, factorint, n_order, nextprime, nthroot_mod
from sympy import primerange, primitive_root, symbols
from sympy.polys.rings import ring
from sympy.polys.domains import GF

from verify_first_case_eisenstein_root_descent import multiply


def test_endpoints():
    cases = 0
    for d, e in product(range(-9, 10), repeat=2):
        if gcd(d, e) != 1:
            continue
        lines = ((d, (-1, -1), (2, 1)), (e, (1, 0), (1, 2)),
                 (d + e, (0, -1), (1, 1)), (d - e, (0, 1), (1, -1)))
        for line, eta, scalar in lines:
            reflected = multiply(eta, (d - e, -e))
            assert (d - reflected[0], e - reflected[1]) == multiply(scalar, (line, 0))
            cases += 1
    return cases


def test_shifted_theta(p):
    q = int(nextprime(p))
    while (q - 1) % p:
        q = int(nextprime(q))
    zeta = next(x for x in range(2, q) if pow(x, p, q) == 1)

    def theta(x):
        result = 1
        for i in range(1, p):
            result = result * pow(1 - pow(zeta, i, q) * x, i, q) % q
        return result

    checked = 0
    for x in range(1, q):
        complement = (1 - pow(x, p, q)) % q
        if not complement:
            continue
        assert theta(zeta * x) * complement % q == theta(x) * pow(1 - x, p, q) % q
        checked += 1
    return checked


def test_residue_at_three(p):
    polynomial_ring, z = ring("z", GF(3))
    var = symbols("x")
    phi = polynomial_ring.from_list([1] * p)
    assert cyclotomic_poly(p, var) == sum(var**i for i in range(p))
    half = (p - 1) // 2
    for eps in (1, -1):
        theta, root = polynomial_ring.one, polynomial_ring.one
        for i in range(1, p):
            term = 1 - eps * z**i
            theta = (theta * (term**i % phi)) % phi
            if i <= half:
                root = (root * term * (-eps)**(p-i)) % phi
        assert theta == root**p % phi
    return 2


def primitive_element(field, q, degree):
    order = q**degree - 1
    prime_factors = list(factorint(order))
    for code in range(1, order + 1):
        coefficients = [(code // q**i) % q for i in range(degree)]
        element = field(coefficients)
        if all(element**(order // r) != field.one() for r in prime_factors):
            return element
    raise AssertionError("No generator in the finite field")


def test_negative_center_frobenius():
    checked = forced = positive_split = positive_inert = 0
    for p, q in product((5, 7, 11, 13), (2, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)):
        if p == q:
            continue
        sign = 1 if q % 3 == 1 else -1
        degree = lcm(int(n_order(q, p)), 1 if sign == 1 else 2)
        size = q**degree
        if size > 60000:
            continue
        field = fq_default_ctx(q, degree, "z")
        g = primitive_element(field, q, degree)
        one = field.one()
        zeta = g**((size - 1) // p)
        subgroup = g**p
        roots = {}
        value = root = one
        for _ in range((size - 1) // p):
            roots[value] = root
            value, root = value * subgroup, root * g
        for x, xi in roots.items():
            y = one - x
            if y not in roots or x**q != (x if sign == 1 else y):
                continue
            upsilon = roots[y]
            gamma, phase = one, zeta
            for i in range(1, p):
                gamma *= ((one - phase * xi) / (one - phase * upsilon))**i
                phase *= zeta
            readout = gamma**((size - 1) // p)
            assert readout**p == one and readout**(q*q-sign) == one
            if (q*q-sign) % p:
                forced += 1
            elif readout != one:
                positive_split += int(sign == 1)
                positive_inert += int(sign == -1)
            checked += 1
    assert min(forced, positive_split, positive_inert) > 0
    return checked, forced, positive_split, positive_inert


def test_special_endpoint_two():
    counts = []
    for p in (5, 7, 11, 13, 17, 19):
        count = 0
        for q in primerange(7, 10000):
            if q % 3 != 1 or q % p not in (1, p - 1):
                continue
            rational_root = nthroot_mod(2, p, q)
            if rational_root is None:
                continue
            degree = 1 if q % p == 1 else 2
            field = fq_default_ctx(q, degree, "z")
            size = q**degree
            if degree == 1:
                zeta = field(pow(int(primitive_root(q)), (q - 1)//p, q))
            else:
                for shift in range(q):
                    zeta = (field.gen() + field(shift))**((size - 1)//p)
                    if zeta != field.one():
                        break
            assert zeta != field.one() and zeta**p == field.one()
            zeta_i, theta = zeta, field.one()
            for i in range(1, p):
                theta *= (1 - zeta_i * field(int(rational_root)))**i
                zeta_i *= zeta
            assert theta**((size - 1)//p) == field.one()
            count += 1
        counts.append(count)
    return counts


def test_once_reflected_endpoint():
    field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(19)([2, -1, 1]), var="w")
    w = field.gen()
    zeta = 12 - w
    r, xi, upsilon = field(4), field(9), field(16)
    assert zeta != 1 and zeta**5 == 1 and r**5 == -field(2)
    assert xi**5 + upsilon**5 == 1 and xi**5 / upsilon**5 == r
    gamma = field.one()
    for i in range(1, 5):
        gamma *= ((1-zeta**i*xi)/(1-zeta**i*upsilon))**i
    readout = gamma**72
    assert readout == w + 11 and readout != 1
    return readout


if __name__ == "__main__":
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    print("Four marked line identities:", test_endpoints())
    print("Shift identities at finite-field points:", sum(test_shifted_theta(p) for p in primes))
    print("Explicit roots modulo three in the full cyclotomic algebra:",
          sum(test_residue_at_three(p) for p in primes))
    print("Anti-invariant readouts, forced zeros, nonzero split/inert:",
          test_negative_center_frobenius())
    print("Special endpoint two, split primes with q^2=1 mod p:",
          test_special_endpoint_two())
    print("Once-reflected sample over GF(19^2):", test_once_reflected_endpoint())
