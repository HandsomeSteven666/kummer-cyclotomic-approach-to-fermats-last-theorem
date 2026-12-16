"""Recover the three p=59 survivors and test normalized tangent values."""

from math import prod

from flint import fmpz_mod_poly_ctx
from sympy import divisors, n_order, primerange

from verify_second_case_three_side_auxiliary_sieve import sieve


def verify_dimensions():
    for p in primerange(5, 251):
        for f in divisors(p - 1):
            weights = [2, 1, 2] + [3] * (p - 4)
            actual = sum(m for k, m in enumerate(weights) if (k + 1) % f == 0)
            formula = 3 * (p - 1) // f - (f == 1) - 2 * (2 % f == 0) - (3 % f == 0)
            assert actual == formula
            assert sum(weights) == 3 * p - 7


def tangent_certificate(q, point):
    p = 59
    a, b, c = point
    f = int(n_order(q, p))
    assert f == 29 and (pow(a, p, q) + pow(b, p, q) + pow(c, p, q)) % q == 0
    ring = fmpz_mod_poly_ctx(q)
    t = ring.gen()
    phi = ring([1] * p)
    exponent = (q**f - 1) // p
    numerator = ring(a) + b * t
    denominator = (a + c) * (1 - t)
    assert denominator.gcd(phi).is_one() and numerator.gcd(phi).is_one()
    residue = numerator.pow_mod(exponent, phi) - denominator.pow_mod(exponent, phi)
    factors = [factor for factor, _ in phi.factor()[1]]
    assert [factor.degree() for factor in factors] == [f, f]
    for factor in factors:
        extension_test = numerator.pow_mod(exponent, factor) == denominator.pow_mod(exponent, factor)
        assert extension_test == ((residue % factor).is_zero())
    if q == 137:
        assert pow(q, f, p * p) == 1 and pow(59, exponent, q) == 1
        for u in range(1, p):
            difference = 1 - t.pow_mod(u, phi)
            assert difference.pow_mod(exponent, phi).is_one()
    return int(residue[0]), residue.gcd(phi).degree()


if __name__ == "__main__":
    verify_dimensions()
    for q, expected in [(67, False), (1733, True)]:
        assert q % 49 == 18 and int(n_order(q, 7)) == 3
        ring = fmpz_mod_poly_ctx(q)
        value = (1 - ring.gen()).pow_mod((q**3 - 1) // 7, ring([1] * 7))
        assert value.is_one() == expected
        print(f"p=7 q={q} normalized side cusp allowed={expected}")
    old = {q: sieve(59, q)[1] for q in (53, 137, 277)}
    assert old == {53: [(0, 1), (1, 0)], 137: [(0, 1), (1, 0)], 277: [(149, 149)]}
    expected = {53: (4, 0), 137: (0, 58), 277: (251, 0)}
    for q, survivors in old.items():
        t, w = survivors[0]
        result = tangent_certificate(q, (-t, -w, 1))
        assert result == expected[q]
        print(f"p=59 q={q} old={survivors} tangent (constant, gcd degree)={result}")
    forced = [q for q in primerange(2, 312) if q not in (59, 137)]
    assert len(forced) == 62 and all(q % 59 != 1 for q in forced)
    product = prod(forced)
    assert product % 2262 == 0
    lower_d = 59**4 * 2262 * product**2 // 179 + 1
    assert lower_d > 10**250
    assert (59**3 * product * lower_d)**59 > 118 * 10**22279
