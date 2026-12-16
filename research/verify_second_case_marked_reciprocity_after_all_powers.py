"""Check marked residue symbols and the weight-one local coefficient exactly."""

from math import gcd, prod
from fractions import Fraction

from sympy import Poly, Symbol, cyclotomic_poly, factorint, isprime


def valuation(integer, prime):
    assert integer
    count = 0
    while integer % prime == 0:
        integer //= prime
        count += 1
    return count


def check_binary_value(p, x_num, x_den):
    difference = x_num - x_den
    assert gcd(x_num, x_den) == 1 and x_den % p
    d = valuation(difference, p)
    assert d >= 1
    value, remainder = divmod(x_num**p - x_den**p, p * difference)
    assert remainder == 0 and value > 1
    factors = {int(q): int(k) for q, k in factorint(value).items()}
    assert prod(q**k for q, k in factors.items()) == value
    # SymPy uses a deterministic primality test below this threshold.
    assert all(q < 2**64 and isprime(q) and q % p == 1 for q in factors)

    t = min(valuation(k, p) for k in factors.values())
    assert t <= d - 1
    marks = []
    for q, exponent in sorted(factors.items()):
        residue = x_num * pow(x_den, -1, q) % q
        assert residue != 1 and pow(residue, p, q) == 1
        symbol = pow(p, (q - 1) // p, q)
        mark = next(j for j in range(p) if pow(residue, j, q) == symbol)
        marks.append((q, exponent // p**t, mark))
    digit = difference // p**d * pow(x_den, -1, p)
    expected = -digit * pow(12, -1, p) if t == d - 1 else 0
    assert sum(k * j for q, k, j in marks) % p == expected % p
    return d, t, marks


def check_local_projection(p):
    # Exact pi-adic valuation in the basis 1,pi,...,pi^(p-2).
    # Sum k*zeta^(ik) = -p/(1-zeta^i); the weights can be known mod p^2.
    variable = Symbol("z")
    cyclotomic = Poly(cyclotomic_poly(p, variable), variable)
    e = p - 1
    coefficients = [0] * p
    for i in range(1, p):
        teich = pow(i, p, p**2)
        inverse = pow(teich, -1, p**2)
        for k in range(1, p):
            coefficients[(i * k) % p] -= k * inverse
    numerator = 12 * Poly.from_list(coefficients[::-1], variable)
    numerator -= Poly(e * p * (1 - variable), variable)
    in_pi = numerator.rem(cyclotomic).compose(Poly(1 - variable, variable))
    # numerator/(12*e*p) is E_1(1/pi) - pi/12 to this precision.
    order = min(e * valuation(int(c), p) + power[0] - e
                for power, c in in_pi.terms() if c)
    assert order >= 2


def check_tower_thresholds():
    z = Symbol("z")
    for threshold, hilbert_layer, expected in [
        (73, False, z**2 + 72*z + 32),
        (17, True, z**4 + 54*z**3 + 1009*z**2 + 7176*z + 12192),
    ]:
        p = z + threshold
        degree = p * (p - 1) if hilbert_layer else p - 1
        wild_primes = p if hilbert_layer else 1
        marked_primes = degree if hilbert_layer else 2 * degree
        generators = marked_primes - degree / 2 - wild_primes - 1
        cost = p * degree / 2 + p * wild_primes
        margin = Poly(4 * (generators**2 - 4*generators - 4*cost), z)
        assert margin == Poly(expected, z)
        assert all(c > 0 for c in margin.all_coeffs())

    p = z + 17
    e = p - 1
    split_set = e / 2 + 2
    first_rank = 2*e - split_set - e/2 - split_set - 1
    assert (first_rank - (3 + z/2)).expand() == 0
    rank_over_compositum = p**3 * (split_set - e/2 - 1) - 1
    assert (rank_over_compositum - (p**3 - 1)).expand() == 0
    excess = p**4 * (e/2 + 1)
    margin = Poly(rank_over_compositum**2 - 4*rank_over_compositum - 4*excess, z)
    assert margin == Poly(p**6 - 2*p**5 - 2*p**4 - 6*p**3 + 5, z)
    assert all(c > 0 for c in margin.all_coeffs())

    tau = Fraction(1, 4)
    for p, rational_primes, rank, closed_form in [
        (23, 1, 10, Fraction(5, 4) - Fraction(22, 16)),
        (7, 2, 8, Fraction(5, 4) - Fraction(6, 4)),
        (13, 1, 9, Fraction(52 - 5*12, 32)),
    ]:
        e = p - 1
        relation_bound = rank + e // 2 + 1
        quadratic = 1 - rank*tau + relation_bound*tau**2
        assert quadratic == closed_form
        assert quadratic + rational_primes*e*tau**p < 0


if __name__ == "__main__":
    sizes = [(7, 1), (7, 2), (7, 3), (7, 4), (11, 1), (11, 2),
             (13, 1), (17, 1)]
    case_count = 0
    for p, depth in sizes:
        for denominator, unit in [(1, 1), (-1, 1), (1, 2)]:
            numerator = denominator + unit * p**depth
            d, t, marks = check_binary_value(p, numerator, denominator)
            assert d == depth
            case_count += 1
            if (p, numerator, denominator) == (7, 4803, 1):
                assert marks == [(9293203039, 1, 2), (188756747341, 1, 5)]
                print("p=7, x=4803, d=4, marked primes:", marks)
    for p in (7, 11, 13, 17, 19, 23):
        check_local_projection(p)
    check_tower_thresholds()
    print(f"{case_count} exact binary values; 6 cyclotomic local projections.")
    print("All binary samples have t=0. The projection check is independent of t.")
    print("Three ordinary tower margins and three inertia-power bounds verified.")
