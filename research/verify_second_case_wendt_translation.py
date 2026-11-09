"""Check the exact translation systems for the two Wendt configurations."""

import json
from fractions import Fraction
from functools import cache
from itertools import combinations, islice
from math import comb, factorial, gcd, prod
from pathlib import Path

from sympy import bernoulli, factorint, isprime


ROOT = Path(__file__).resolve().parent


def derivative_row(degrees, order, center, p):
    return [comb(degree, order)*pow(center, degree-order, p) % p
            if degree >= order else 0 for degree in degrees]


def consistent(rows, targets, p):
    pivots = {}
    for row, target in zip(rows, targets, strict=True):
        reduced = [value % p for value in (*row, target)]
        for i in range(len(row)):
            coefficient = reduced[i]
            if not coefficient:
                continue
            if i not in pivots:
                inverse = pow(coefficient, -1, p)
                pivots[i] = [value*inverse % p for value in reduced]
                break
            reduced = [(value-coefficient*pivot) % p
                       for value, pivot in zip(reduced, pivots[i], strict=True)]
        else:
            if reduced[-1]:
                return False
    return True


def translation_systems(p, support):
    degrees = sorted(support)
    assert not support or min(degrees) >= 3 and max(degrees) <= p-3
    top = max(degrees, default=1)
    absent = sorted(set(range(2, top+1))-support)
    rows = [derivative_row(degrees, j, 1, p) for j in (1, *absent)]
    targets = [1]+[0]*len(absent)
    reciprocal = consistent(rows, targets, p)
    odd_absent = [j for j in absent if j % 2]
    odd_orders = [1, *odd_absent]
    odd_derivatives = [derivative_row(degrees, j, 1, p) for j in range(1, top+1, 2)]
    parity = consistent(odd_derivatives, [1]+[0]*((top-1)//2), p)
    minus_one = False
    if parity:
        zeros = [0]*len(degrees)
        minus_rows = [row+zeros for row in odd_derivatives]
        minus_targets = [pow(2, -1, p)]+[0]*(len(odd_derivatives)-1)
        for j in odd_orders:
            minus_rows.append(zeros+derivative_row(degrees, j, 1, p))
            minus_targets.append(pow(2, -1, p) if j == 1 else 0)
        for j in range(2, top+1, 2):
            row = derivative_row(degrees, j, 1, p)
            factor = (pow(2, j, p)-1) % p
            if j in absent or not factor:
                minus_rows.append(row+[-factor*c for c in row])
                minus_targets.append(0)
        minus_one = consistent(minus_rows, minus_targets, p)
    centers = []
    full_centers = []
    if reciprocal:
        for q in range(2, p):
            third = [derivative_row(degrees, j, q, p) for j in odd_orders]
            third_targets = targets+[pow(2, -1, p)]+[0]*len(odd_absent)
            if not consistent(rows+third, third_targets, p):
                continue
            centers.append(q)
            origin = (1+q)*pow(3, -1, p) % p
            even_rows = []
            for j in absent:
                if j % 2:
                    continue
                factor = (pow(3, j, p)-1)*(pow(2, j, p)-1)
                at_third = derivative_row(degrees, j, q, p)
                at_origin = derivative_row(degrees, j, origin, p)
                even_rows.append([factor*a-2*b for a, b in zip(at_third, at_origin, strict=True)])
            if consistent(rows+third+even_rows, third_targets+[0]*len(even_rows), p):
                full_centers.append(q)
    assert parity == reciprocal == (pow(2, -1, p) in centers)
    return {"two_centers": reciprocal, "three_centers": centers, "with_even_rows": full_centers,
            "centered_parity": parity, "minus_one_with_even_rows": minus_one}


@cache
def prime_factors(n):
    factors = factorint(n)
    assert prod(int(p)**int(v) for p, v in factors.items()) == n
    assert all(p < 2**64 and isprime(p) for p in factors)
    return tuple(sorted(map(int, factors)))


def complementary_residue(p, k, g):
    scale = (pow(g, k, p)-1) % p
    assert scale
    carry_sum = sum((g*a//p)*pow(a, k-1, p) for a in range(1, p)) % p
    return k*pow(g, k-1, p)*carry_sum*pow(scale, -1, p) % p


def verify_irregularity_at_most_ten():
    r = 10
    first_bound = 1+(2*r)*(2*r+1)//2
    one_even_bound = 1+(r+1)*(r+2)//2
    bernoulli_numbers = {d: Fraction(bernoulli(d)) for d in range(2, first_bound+1, 2)}
    recurrence = {0: Fraction(1), 1: Fraction(-1, 2)}
    for d, value in bernoulli_numbers.items():
        recurrence[d] = -sum(comb(d+1, j)*b for j, b in recurrence.items())/(d+1)
        assert recurrence[d] == value
    nums = {d: abs(value.numerator) for d, value in bernoulli_numbers.items()}
    multiple = set()
    for d in nums:
        for k in range(2, d, 2):
            common = gcd(nums[d], nums[k])
            multiple.update(p for p in prime_factors(common) if p >= d+3)
    assert sorted(multiple) == [157, 379, 467, 587, 617, 691, 4003]
    exceptional_pairs = {(p, d) for p in multiple for d, n in nums.items() if d <= p-3 and n % p == 0}
    coefficients = [Fraction(2**d*(2**d-1), factorial(d))*bernoulli_numbers[d]
                    for d in range(2, 2*r+3, 2)]
    shared = set()
    for d in range(2*r+4, one_even_bound+1, 2):
        for coefficient in coefficients:
            common = gcd(nums[d], abs(coefficient.numerator))
            shared.update((p, d) for p in prime_factors(common) if p >= d+3)
    assert shared == {(683, 32)}
    low_pairs = {(p, d) for d in range(2, 2*r+3, 2)
                 for p in prime_factors(nums[d]) if p >= d+3}
    checks = []
    for p, d in sorted(exceptional_pairs | shared | low_pairs):
        k = p+1-d
        assert 2 <= k <= p-3 and k % 2 == 0
        bases = list(islice((g for g in range(2, p) if pow(g, k, p) != 1), 2))
        assert len(bases) == 2
        values = [complementary_residue(p, k, g) for g in bases]
        total = sum(pow(a, k, p*p) for a in range(1, p)) % (p*p)
        assert total % p == 0 and values[0] == values[1] == total//p != 0
        checks.append({"p": p, "d": d, "complement": k, "bases": bases, "residue": values[0]})
    assert len(checks) == 20
    return {"maximum_irregularity": r, "first_degree_bound": first_bound,
            "one_even_degree_bound": one_even_bound, "multiple_low_even_primes": sorted(multiple),
            "tanh_coefficients": list(map(str, coefficients)), "tanh_exceptions": sorted(shared),
            "complementary_residues": checks}


def main():
    # These sets are combinatorial models rather than actual irregular indices.
    p = 23
    models = []
    for size in range(7):
        for indices in combinations(range(10, p-2, 2), size):
            support = set(indices)|{p-k for k in indices}
            result = translation_systems(p, support)
            if result["two_centers"]:
                models.append({"p": p, "model_indices": indices, "support": sorted(support), **result})
    assert len(models) == 9 and all(not model["with_even_rows"] for model in models)
    adjacent = translation_systems(29, {14, 15})
    assert not adjacent["centered_parity"]
    indices = {10, 12, 16, 20, 24}
    strengthened = translation_systems(29, indices | {29-k for k in indices})
    assert strengthened["three_centers"] == [15]
    assert not strengthened["with_even_rows"] and not strengthened["minus_one_with_even_rows"]
    dense = set(range(10, 27, 2))
    surviving = translation_systems(29, dense | {29-k for k in dense})
    assert surviving["with_even_rows"] == list(range(2, 29))
    result = {"bounded_irregularity": verify_irregularity_at_most_ten(), "spectra_at_23": 64,
              "models_passing_centered_parity": models, "single_adjacent_pair_at_29": adjacent,
              "joint_elimination_at_29": {"model_indices": sorted(indices), **strengthened},
              "surviving_dense_model_at_29": {"model_indices": sorted(dense), **surviving}}
    output = ROOT/"second_case_wendt_translation_checks.json"
    output.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n")
    print(f"Verified 20 complementary residues and synthetic translation systems. Wrote {output.name}.")


if __name__ == "__main__":
    main()
