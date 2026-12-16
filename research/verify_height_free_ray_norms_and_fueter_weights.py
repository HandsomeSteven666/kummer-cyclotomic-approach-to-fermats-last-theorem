"""Exact coefficient and local checks for the ray norm bounds. No global point is assumed."""

from fractions import Fraction
from math import comb

from sympy import Poly, Symbol, ZZ, bernoulli, isprime, primerange, primitive_root


def character_sum(coefficients, k, p):
    # Coefficients are indexed by sigma_i^{-1}.
    return sum(c * pow(i, k - 1, p) for i, c in enumerate(coefficients) if i) % p


def weight(coefficients):
    p = len(coefficients)
    return sum(abs(coefficients[i] - coefficients[-i]) for i in range(1, (p + 1) // 2))


def check_characters(p):
    fueter = {j: [j * i // p for i in range(p)] for j in (2, 3)}
    combined = [3 * fueter[2][i] - fueter[2][3 * i % p] for i in range(p)]
    half = [0] * p
    interior = [0] * p
    for i in range(1, (p + 1) // 2):
        half[i], remainder = divmod(combined[i] - combined[-i], 2)
        assert remainder == 0
        diff = 2 * (fueter[3][2*i % p] - fueter[3][-2*i % p])
        interior[i], remainder = divmod(diff - fueter[3][i] + fueter[3][-i], 2)
        assert remainder == 0
    assert weight(fueter[2]) == (p - 1) // 2
    assert weight(fueter[3]) == 2 * ((p - 1) // 3)
    assert weight(half) == (2 * (p - 1) + 2) // 3
    assert weight(interior) == weight(half)
    assert character_sum(interior, 2, p) == 0
    assert character_sum(half, 0, p) == 0
    for j in (2, 3):
        quotient = (pow(j, p - 1, p * p) - 1) // p
        assert character_sum(fueter[j], 0, p) == j * quotient % p
    for k in range(2, p - 2, 2):
        numerator, denominator = map(int, bernoulli(k).as_numer_denom())
        scalar = numerator * pow(k * denominator, -1, p)
        factors = {j: (j - pow(j, 1 - k, p)) % p for j in (2, 3)}
        for j in (2, 3):
            assert character_sum(fueter[j], k, p) == factors[j] * scalar % p
        assert 2 * character_sum(half, k, p) % p == factors[2] * factors[3] * scalar % p
        assert (2 * character_sum(interior, k, p)
                - (pow(2, 2-k, p) - 1) * factors[3] * scalar) % p == 0
    return (p - 3) // 2


def valuation(n, p):
    assert n != 0
    count = 0
    while n % p == 0:
        n //= p
        count += 1
    return count


def check_local_content(p, ell, e):
    # The synthetic triple imposes only the local valuations used in the proof.
    z = Symbol("z")
    a, b = ell**e, 1
    c = -1 + ell**(p * e - int(ell == p))
    numerator = (b + z*c) * (c + z*a) * (a + z*b)
    denominator = (z*b + c) * (z*c + a) * (z*a + b)
    uniformizer = Symbol("l")
    # Eisenstein basis 1, l, ..., l^{p-2} at l=1-z.
    cyclotomic = Poly(sum((-1)**j * comb(p, j+1) * uniformizer**j
                          for j in range(p)), uniformizer, domain=ZZ)

    def local_val(expr):
        polynomial = Poly(expr.subs(z, 1-uniformizer), uniformizer, domain=ZZ).rem(cyclotomic)
        if ell == p:
            return min(j + (p-1)*valuation(int(v), p)
                       for (j,), v in polynomial.terms() if v)
        return min(valuation(int(v), ell) for v in polynomial.all_coeffs() if v)

    if ell == p:
        assert local_val(denominator) == 1
        assert local_val(numerator + denominator) >= (p-1)*e + 2
        assert local_val(numerator**2 - denominator**2) - 2 >= (p-1)*e
    else:
        assert ell == 2 and local_val(denominator) == 0
        assert local_val(numerator + denominator) >= e+1
        assert local_val(numerator - denominator) == 1


def check_thresholds(p):
    h = (p - 1) // 2
    assert Fraction((2*(p-1)+2)//3, p-1) <= Fraction(27, 40)
    assert 4**(13*p - 40) > 2**40 * (2*p)**80
    assert 2**(13*p - 40) > (4*p)**40
    for degree in (p, p**2):
        length = 100*p
        r_lower = (3 * degree * (2*(length+1)-5*(p-1)))//8 - 1
        assert Fraction(degree*(length+1), r_lower) < Fraction(138, 100)
    assert 100*p > 278 + 138*h


def check_local_ray_model(p):
    # The splitting of the full fixed field is supplied by Chebotarev. This
    # finite check tests the cyclotomic/2 splitting and the nonzero ray vector.
    for multiplier in range(2, 100000, 2):
        ell = multiplier*p*p + 1
        if isprime(ell) and pow(2, (ell-1)//p, ell) == 1:
            break
    else:
        raise AssertionError("no split test prime in range")
    z = pow(int(primitive_root(ell)), (ell-1)//p, ell)
    for k in (2, 4):
        y = [0] + [pow(z, pow(i, 1-k, p), ell) for i in range(1, p)]
        assert all(pow(y[i], p, ell) == 1 and y[i]*y[-i] % ell == 1
                   and pow(y[i], (ell-1)//p, ell) == 1 for i in range(1, p))
        assert all(any(pow(y[i], 2, ell) != pow(z, i*j, ell) for i in (1, 2))
                   for j in range(p))
    return ell


if __name__ == "__main__":
    primes = list(primerange(7, 252))
    weights = sum(check_characters(p) for p in primes)
    for p in (5, 7, 11, 37):
        for ell in (2, p):
            for e in (1, 2, 3):
                check_local_content(p, ell, e)
    thresholds = list(primerange(37, 1000))
    for p in thresholds:
        check_thresholds(p)
    models = [(p, check_local_ray_model(p)) for p in (7, 11, 19, 37)]
    print("Split finite residue models (p, ell):", models)
    print(f"{len(primes)} primes, {weights} Bernoulli weights, 24 local models, "
          f"{len(thresholds)} threshold checks passed")
