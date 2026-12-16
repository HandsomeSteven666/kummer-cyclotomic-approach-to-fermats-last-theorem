"""Exact local and representation checks for the multi-conductor affine rank."""

from itertools import product
from math import gcd, prod

from sympy import Poly, nextprime, symbols
from sympy.ntheory import primitive_root
from sympy.polys.numberfields import prime_decomp


def rank_mod_p(rows, p):
    basis = {}
    for row in rows:
        row = [v % p for v in row]
        for col in sorted(basis):
            coeff = row[col]
            if coeff:
                row = [(a - coeff * b) % p for a, b in zip(row, basis[col])]
        pivot = next((i for i, v in enumerate(row) if v), None)
        if pivot is not None:
            inv = pow(row[pivot], -1, p)
            basis[pivot] = [inv * v % p for v in row]
    return len(basis)


def verify_regular_translation_spaces(conductors, p):
    points = list(product(*(range(ell) for ell in conductors)))
    rows = [[1] * len(points)]
    for index, ell in enumerate(conductors):
        for value in range(1, ell):
            rows.append([int(g[index] == value) - int(g[index] == 0)
                         for g in points])
    expected_rank = 1 + sum(ell - 1 for ell in conductors)
    assert rank_mod_p(rows, p) == expected_rank
    return expected_rank - 1


def verify_endpoint_splitting(ell, p):
    q = int(nextprime(ell * p))
    while (q - 1) % (ell * p):
        q = int(nextprime(q))
    modulus = q**3
    unit_group_order = (q - 1) * q**2
    root = pow(int(primitive_root(modulus)), unit_group_order // ell, modulus)
    assert pow(root, ell, modulus) == 1 and root % q != 1
    checks = 0
    for index, j in product(range(ell), repeat=2):
        left, right = pow(root, index, modulus), pow(root, j, modulus)
        for numerator, denominator in (
            (1 - left * q, 1 - right * q),
            (q - left, q - right),
        ):
            residue = numerator * pow(denominator, -1, modulus) % modulus
            assert pow(residue, unit_group_order // gcd(p, unit_group_order), modulus) == 1
            checks += 1
    return checks


def verify_overlap_bound():
    primes = [2, 3, 5, 7, 11]
    conductors = [3, 5, 7]
    checks = 0
    for valuations in product([2, 3, 5, 7, 15, 35, 105], repeat=4):
        vals = [*valuations, 105]
        outside_intersection = prod(q**v for q, v in zip(primes, vals)
                                    if v % prod(conductors))
        product_of_complements = prod(
            prod(q**v for q, v in zip(primes, vals) if v % ell)
            for ell in conductors
        )
        assert product_of_complements % outside_intersection == 0
        checks += 1
    return checks


if __name__ == "__main__":
    conductors, p = [3, 5, 7], 13
    x = symbols("x")
    local_cases = 0
    for ell in conductors:
        for t in (ell, 1 + ell):
            factors = prime_decomp(ell, Poly(x**ell - t, x))
            assert [(prime.e, prime.f) for prime in factors] == [(ell, 1)]
            local_cases += 1
    print("Totally ramified pure local fields:", local_cases)
    print("Independent directions after quotienting by constants:",
          verify_regular_translation_spaces(conductors, p))
    print("Endpoint ratios in the p-th powers modulo q^3:",
          sum(verify_endpoint_splitting(ell, p) for ell in conductors))
    print("Prime-valuation overlap certificates:", verify_overlap_bound())
