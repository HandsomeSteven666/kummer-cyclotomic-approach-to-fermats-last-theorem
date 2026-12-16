"""Exact arithmetic for SECOND_CASE_UNIFORM_SMALL_IRREGULARITY_SPLITTING.md."""

import json
from collections import defaultdict
from math import isqrt, prod
from pathlib import Path

from flint import fmpq, fmpz, fmpz_mod_poly_ctx
from sympy import factorint


HERE = Path(__file__).resolve().parent
W34 = 151628697551


def batch_common_divisors(numbers):
    """For each input n, compute gcd(n, product of all other inputs)."""
    tree = [numbers]
    while len(tree[-1]) > 1:
        layer = tree[-1]
        tree.append([layer[i] * layer[i + 1] if i + 1 < len(layer) else layer[i]
                     for i in range(0, len(layer), 2)])
    remainders = tree[-1]
    for layer in reversed(tree[:-1]):
        remainders = [remainders[i // 2] % (value * value)
                      for i, value in enumerate(layer)]
    assert all(r % n == 0 for r, n in zip(remainders, numbers))
    return [n.gcd(r // n) for r, n in zip(remainders, numbers)]


def largest_prime_factor(numbers):
    factors = set()
    for n in set(numbers):
        row = factorint(int(n))
        assert prod(p ** e for p, e in row.items()) == n
        factors.update(row)
    assert all(fmpz(p).is_prime() for p in factors)
    return max(factors)


def uniform_arithmetic():
    weights = range(2, 5052, 2)
    numerators = [abs(fmpq.bernoulli(w).p) for w in weights]
    shared = largest_prime_factor(batch_common_divisors(numerators))
    euler = largest_prime_factor(n.gcd(fmpz.euler_number(w))
                                 for w, n in zip(weights, numerators))
    assert shared == 129023 and euler == 277
    assert all(n % 2124679 for n in numerators)
    print(f"w <= 5050: largest common Bernoulli prime {shared}, "
          f"largest simultaneous Bernoulli/Euler prime {euler}")

    rows = json.loads((HERE / "bernoulli_numerator_factors_to_206.json").read_text())["factors"]
    candidates = {}
    for w in range(2, 200, 2):
        primes = rows.get(str(w), [])
        assert prod(primes) == numerators[(w - 2) // 2]
        assert all(fmpz(p).is_prime() for p in primes)
        for p in primes:
            if p > 10 ** 11:
                candidates[p] = w
    assert len(candidates) == 187
    assert {p for p, w in candidates.items() if w <= 34} == {W34}
    print("187 low-weight candidates above 10^11; 186 remain after the weight-34 test.")


def finite_spectra():
    table = json.loads((HERE / "second_case_depth_sparse_checks.json").read_text())
    data = defaultdict(set)
    for p, w, _ in table["residues_mod_p_squared"]:
        data[p].add(w)
    assert len(data) == 16194 and max(data) < 500000
    central = {p for p, js in data.items() if p-3 in js or any(p-1-w in js for w in js)}
    side = {p for p, js in data.items() if any(p+1-w in js for w in js)}
    assert central == {16843} and data[16843] == {16840} and not side
    print("16194 recorded irregular spectra below 500000 pass the joint splitting test.")


def high_bernoulli_residue(p):
    """Return sum_{1<=k<=n} k^-3 and B_(p-3) modulo p, n=(p-1)/2."""
    assert p > 5 and fmpz(p).is_prime()
    n = (p - 1) // 2
    b = isqrt(n)
    blocks = n // b
    ring = fmpz_mod_poly_ctx(p)

    def product_polynomial(lo, hi):
        if hi == lo + 1:
            return ring([lo, 1])
        mid = (lo + hi) // 2
        return product_polynomial(lo, mid) * product_polynomial(mid, hi)

    f = product_polynomial(1, b + 1)
    coordinates = list(range(0, blocks * b, b))
    values = []
    for _ in range(4):
        values.append(f.multipoint_evaluate(coordinates))
        f = f.derivative()
    twice_sum = 0
    for value, first, second, third in zip(*values):
        inverse = pow(int(value), -1, p)
        log_first = int(first) * inverse % p
        twice_sum = (twice_sum + int(third) * inverse
                     - 3 * log_first * int(second) * inverse + 2 * log_first ** 3) % p
    tail = sum(pow(k, -3, p) for k in range(blocks * b + 1, n + 1))
    half_sum = (twice_sum * pow(2, -1, p) + tail) % p
    return half_sum, -half_sum * pow(2, -1, p) % p


if __name__ == "__main__":
    finite_spectra()
    uniform_arithmetic()
    for test_p in (7, 11, 37, 101, 1009, 16843):
        h, bnum = high_bernoulli_residue(test_p)
        assert h == sum(pow(k, -3, test_p) for k in range(1, (test_p+1)//2)) % test_p
        exact = fmpq.bernoulli(test_p - 3)
        assert bnum == int(exact.p) * pow(int(exact.q), -1, test_p) % test_p
    residue = high_bernoulli_residue(W34)
    assert residue == (29794008402, 136731693350)
    print(f"p = {W34}: half harmonic sum and B_(p-3) residues {residue}")
