"""Replay the two finite certificates for the regular even residue equations."""

from flint import fmpz_mod_poly_ctx, fq_default_ctx, nmod_poly
from sympy import bernoulli

from verify_first_case_primitive_denominators import fermat_quotient, has_order, is_prime


def cumulant(p, weight):
    x = nmod_poly([0, 1], p)
    derivative_factor = x * (1 - x)
    value = x
    for _ in range(1, weight):
        value = derivative_factor * value.derivative()
    return value


def quadratic_bernoulli_coefficient(p):
    weight = (p + 1) // 2
    quadratic_character = [
        0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
        for a in range(p)
    ]
    weighted_sum = sum(a * sign for a, sign in enumerate(quadratic_character))
    assert weighted_sum % p == 0
    negative_class_number = weighted_sum // p
    value = bernoulli(weight)
    assert (
        int(value.p) * pow(weight * int(value.q), -1, p) % p
        == negative_class_number % p
    )
    return negative_class_number, quadratic_character


def three_point_model():
    p, ell, degree = 191, 67, 95
    weight = degree + 1
    assert is_prime(p) and is_prime(ell) and has_order(ell, degree, p)
    assert fermat_quotient(p, 2) != 0 and fermat_quotient(p, ell) == 47
    exponent = (ell**degree - 1) // p
    assert exponent % p == 119 and 2 * degree == p - 1
    assert (2 + pow(36, p, ell)) % ell == 0
    assert all(value % ell for value in (2, 37, 37))

    negative_class_number, _ = quadratic_bernoulli_coefficient(p)
    assert negative_class_number == -13
    points = (pow(2, -1, p), 2, -1)
    polynomial = cumulant(p, weight)
    coefficients = [
        int(polynomial(x % p)) * pow(negative_class_number, -1, p) % p
        for x in points
    ]
    assert coefficients == [1, 86, 86]
    modulus = fmpz_mod_poly_ctx(ell)([1] * p)
    factors = modulus.factor()[1]
    assert len(factors) == 2
    readings = set()
    for factor, multiplicity in factors:
        assert multiplicity == 1 and factor.degree() == degree and factor.is_irreducible()
        field = fq_default_ctx(modulus=factor, var="z")
        z = field.gen()
        assert z != 1 and z**p == 1
        roots = [z**i for i in range(p)]
        logarithms = {root: i for i, root in enumerate(roots)}

        def read(a, b, k):
            return sum(
                pow(i, -k, p) * logarithms[(a + b * roots[i]) ** exponent]
                for i in range(1, p)
            ) * pow(p - 1, -1, p) % p

        pairs = ((1, 1), (1, 36), (36, 1))
        assert (
            [read(a, b, 1) for a, b in pairs]
            == [exponent * x % p for x in points]
            == [155, 47, 72]
        )
        unit_reading = read(1, -1, weight)
        side_reading = read(1, 36, weight)
        assert read(1, 1, weight) == unit_reading
        assert read(36, 1, weight) == side_reading
        assert side_reading != coefficients[1] * unit_reading % p
        readings.add((unit_reading, side_reading))
    assert readings == {(129, 179), (62, 12)}
    print("p=191, ell=67: old residue filter passes; weight 96 rejects")


def binary_cyclotomic_power(p, exponent):
    """Coefficients of (1+X)^exponent, first modulo X^p-1 and then Phi_p."""
    full = (1 << p) - 1
    value, shift = 1, 1
    for digit in reversed(bin(exponent)[2:]):
        if digit == "1":
            value ^= ((value << shift) & full) | (value >> (p - shift))
        shift = 2 * shift % p
    if value >> (p - 1):
        value ^= full
    return value


def parity_certificate():
    p, degree = 3511, 1755
    weight = degree + 1
    assert is_prime(p) and 2 * degree == p - 1 and degree % 2 == 1
    assert has_order(2, degree, p)
    assert fermat_quotient(p, 2) == 0 and fermat_quotient(p, 3) == 7
    exponent = (2**degree - 1) // p
    assert exponent % p == 0
    ring = fmpz_mod_poly_ctx(2)
    modulus = ring([1] * p)
    power = (1 - ring.gen()).pow_mod(exponent, modulus)
    witness = binary_cyclotomic_power(p, exponent)
    assert witness.bit_length() - 1 == 3507
    assert power == ring([(witness >> i) & 1 for i in range(p - 1)])
    assert power != ring(1) and power.pow_mod(p, modulus) == ring(1)

    negative_class_number, character = quadratic_bernoulli_coefficient(p)
    assert negative_class_number == -41
    polynomial = cumulant(p, weight)
    fekete = nmod_poly(character, p)
    roots = set()
    for x in range(2, p):
        t = -x * pow(1 - x, -1, p) % p
        value = int(polynomial(x))
        assert (value * (1 - t) + int(fekete(t))) % p == 0
        if value == 0:
            roots.add(x)
    assert roots == {922, 2590}
    assert roots.isdisjoint({pow(x, -1, p) for x in roots})
    print("p=3511, ell=2: nonzero weight 1756 symbol and no two required zeros")


if __name__ == "__main__":
    three_point_model()
    parity_certificate()
