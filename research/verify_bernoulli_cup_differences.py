"""Verify the equal- and unequal-valuation examples and the large prime factors."""

import json
from math import prod
from pathlib import Path

from flint import fmpq, fmpz


def special_value_residue(index, prime, precision):
    quotient = fmpq.bernoulli(index) / index
    modulus = prime**precision
    numerator = int(quotient.numerator)
    denominator = int(quotient.denominator)
    euler = 1 - pow(prime, index - 1, modulus)
    return -euler * numerator * pow(denominator, -1, modulus) % modulus


def main():
    p = 37
    residues = [special_value_residue(n, p, 4) for n in (284, 1616, 37580)]
    assert residues == [399748, 1384059, 1722202]
    assert (residues[1] - residues[0]) % p**3 == 16 * p**2
    assert residues[2] == 34 * p**3

    source = Path(__file__).with_name("bernoulli_numerator_factors_to_206.json")
    factors = json.loads(source.read_text(encoding="utf-8"))["factors"]
    assert set(map(int, factors)) == set(range(4, 207, 2))
    weights = {}
    for index in range(4, 207, 2):
        row = factors[str(index)]
        numerator = abs(int(fmpq.bernoulli(index).numerator))
        assert prod(row) == numerator
        for prime in set(row):
            assert fmpz(prime).is_prime()
            if prime <= 2**31:
                continue
            assert numerator % prime**2 != 0
            assert pow(2, prime - 1, prime**2) != 1
            assert prime not in weights
            weights[prime] = index
    assert len(weights) == 212
    assert (min(weights), weights[min(weights)]) == (4877261843, 166)
    assert (len(str(max(weights))), weights[max(weights)]) == (207, 204)
    print("Verified three residues and 212 distinct large irregular primes.")


if __name__ == "__main__":
    main()
