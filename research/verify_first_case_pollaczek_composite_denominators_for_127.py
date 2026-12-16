"""Integer resultant certificates for the five composite denominators 57..63."""

from argparse import ArgumentParser
from math import gcd, isqrt, prod

from flint import fmpz_poly

from verify_common_factors_of_the_two_pollaczek_minors import exponent_blocks, polynomial_determinant
from verify_first_case_pollaczek_large_prime_denominators import reciprocal_trace


SUPPORT = tuple(range(1, 31)) + (32,)
FACTORS = {
    57: {3: 33, 7: 7, 13: 2, 19: 2, 73: 2, 97: 2, 109: 2, 163: 2,
         487: 2, 757: 2, 83701: 2},
    58: {2: 159, 3: 5, 5: 2, 7: 2, 43: 6, 127: 1, 173: 1, 17837: 1,
         71317: 1, 117517: 1, 42676875557: 1},
    60: {2: 4, 5: 4, 7: 6, 13: 1, 17: 1, 23: 1, 41: 1, 109: 4, 113: 1, 139: 2},
    62: {2: 36, 3: 22, 5: 10, 7: 6, 11: 4, 13: 2, 31: 5, 41: 9, 67: 1,
         151: 1, 251: 1, 13591: 1, 85711: 1, 2302381: 1, 24368941: 1},
    63: {2: 38, 5: 9, 7: 18, 13: 2, 19: 10, 37: 2, 67: 2, 109: 2, 127: 2,
         163: 2, 181: 2, 193: 2, 211: 2},
}


def saturated_trace(rows):
    polynomial = polynomial_determinant(rows)
    assert polynomial and abs(polynomial[0]) == 1
    for order in SUPPORT:
        phi = fmpz_poly.cyclotomic(order)
        while True:
            quotient, remainder = divmod(polynomial, phi)
            if remainder:
                break
            polynomial = quotient
    return reciprocal_trace(polynomial)


def verify(n):
    units = [j for j in range(1, n) if gcd(j, n) == 1]
    head, tail = exponent_blocks(n)
    h = saturated_trace(head)
    chosen = (62, 31) if n == 63 else (1, n-1)
    resultants = []
    degrees = [h.degree()]
    for b in chosen:
        index = units.index(b)
        mixed = head.copy()
        mixed[index] = tail[index]
        polynomial = saturated_trace(mixed)
        value = int(h.resultant(polynomial))
        assert value
        degrees.append(polynomial.degree())
        resultants.append(abs(value))
    common = gcd(*resultants)
    factors = FACTORS[n]
    assert common == prod(p**e for p, e in factors.items())
    for p in factors:
        assert p >= 2 and all(p % d for d in range(2, isqrt(p)+1))
        if p > 2:
            assert pow(2, p-1, p*p) != 1
    print(f"n={n}, rows={chosen}, trace degrees={degrees},"
          f" resultant bits={[v.bit_length() for v in resultants]},"
          f" gcd bits={common.bit_length()}, maximum prime={max(factors)}", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, nargs="*", help="default: all five denominators")
    selected = parser.parse_args().n or FACTORS.keys()
    for n in selected:
        if n not in FACTORS:
            parser.error(f"unlisted denominator {n}")
        verify(n)
