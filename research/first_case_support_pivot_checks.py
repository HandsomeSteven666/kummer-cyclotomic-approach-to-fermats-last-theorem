"""Verify the joint regular-row test for first-case support symbols."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from flint import nmod_poly

from first_case_support_bernoulli_kernel_checks import (
    kernels,
    polynomial_value,
    polylog_coefficients,
)
from teichmuller_depth_scan import is_prime


ROOT = Path(__file__).resolve().parent
SOURCE = "second_case_depth_sparse_checks.json"
FULL_BOUND = 20_000
LOW_INDEX_BOUND = 60


def verify_three_rows():
    # Columns multiply (ab, a, b, 1) in the two-point orbit.
    rows = [
        (2 - 4**j, -(2 - 4**j) * 9**j, -(2 - 4**j) * 4**j,
         (2 - 4**j) * 36**j - 2 * 4**j * 36**j)
        for j in range(3)
    ]
    (a, b, c, _), (d, e, f, _), (g, h, i, _) = rows
    determinant = a * (e*i - f*h) - b * (d*i - f*g) + c * (d*h - e*g)
    solution = tuple(Fraction(n, 7) for n in (-549, 587, -1143))
    assert determinant == -2**5 * 3 * 5 * 7
    assert all(sum(x*y for x, y in zip(row, (*solution, 1))) == 0 for row in rows)
    obstruction = solution[0] - solution[1] * solution[2]
    assert obstruction == Fraction(2 * 3**2 * 37061, 49)
    assert is_prime(37061) and 37061 % 3 == 2
    return {
        "rows": rows,
        "coefficient_determinant": determinant,
        "solution_numerators_over_7": [x.numerator for x in solution],
        "product_obstruction": [obstruction.numerator, obstruction.denominator],
        "only_possible_prime_above_7": 37061,
        "prime_residue_mod_3": 37061 % 3,
    }


def t_to_v(t, p):
    return t * pow(t-1, -1, p) % p


def t_orbit(v, p):
    t = t_to_v(v, p)
    inv_t = pow(t, -1, p)
    inv_complement = pow(1-t, -1, p)
    return sorted({
        t, (1-t) % p, inv_t, (1-inv_t) % p,
        inv_complement, (1-inv_complement) % p,
    })


def cumulant_from_polylog(coefficients, v, p):
    return polynomial_value(coefficients, v, p) * pow(v-1, -1, p) % p


def finite_candidates(p, group, bernoulli, inverse_factorials, s):
    m = s-1
    k = p-m
    target = int(bernoulli[k]) * pow(inverse_factorials[k]*k, -1, p) % p
    assert target != 0
    _, even = polylog_coefficients(p, m)
    polynomial = nmod_poly(even, p) - nmod_poly([-target, target], p)
    common = group.gcd(polynomial)
    roots = {int(v) for v, multiplicity in common.roots() if multiplicity == 1}
    assert len(roots) == common.degree() and 1 in roots
    ratio_candidates = sorted(roots - {1})
    if not ratio_candidates:
        return ratio_candidates, [], []

    _, odd = polylog_coefficients(p, k)
    same_parameter = [v for v in ratio_candidates if polynomial_value(odd, v, p) == 0]
    full_orbit = [
        v for v in same_parameter
        if all(polynomial_value(odd, t_to_v(t, p), p) == 0 for t in t_orbit(v, p))
    ]
    return ratio_candidates, same_parameter, full_orbit


def check_example_631():
    # Independent cumulant recurrence for the single-row survivor.
    p = 631
    indeterminate = nmod_poly([0, 1], p)
    factor = indeterminate * (1-indeterminate)
    cumulant = indeterminate
    at_half = pow(2, -1, p)
    orbit = [2, at_half, p-1]
    values = {}
    for index in range(2, 407):
        cumulant = factor * cumulant.derivative()
        if index in (225, 404, 406):
            values[index] = [int(cumulant(t)) for t in orbit]
    assert values == {225: [175, 0, 456], 404: [265, 329, 265], 406: [537, 216, 537]}
    bernoulli, c, h, inverse_factorials = kernels(p, p-2)
    target = int(bernoulli[404]) * pow(inverse_factorials[404]*404, -1, p) % p
    assert (int(c[2]), int(h[2]), target) == (105, 421, 604)
    assert values[406][1] == 216
    assert (values[404][1] * int(c[2]) - int(h[2]) * target) % p != 0
    return {
        "p": p, "s": 226, "t_orbit": orbit, "cumulants": values,
        "next_even_index": 404, "next_Bk_over_k": target,
        "next_required_cumulant": int(h[2]) * target * pow(int(c[2]), -1, p) % p,
    }


def main():
    source = json.loads((ROOT/SOURCE).read_text(encoding="utf-8"))
    spectrum = defaultdict(set)
    for p, s, _ in source["residues_mod_p_squared"]:
        assert s not in spectrum[p]
        spectrum[p].add(s)
    assert source["bound"] == 500_000
    assert sum(map(len, spectrum.values())) == 20_599
    assert all(p+1-s not in indices for p, indices in spectrum.items() for s in indices)
    half_exceptions = []
    two_point_exceptions = []
    for p, indices in spectrum.items():
        for s in indices:
            k = p+1-s
            a = pow(2, k, p)
            if a == 2:
                half_exceptions.append((p, s))
            if p % 3 == 1 and ((a-1)*(pow(3, k, p)-1)-2) % p == 0:
                two_point_exceptions.append((p, s))
    assert half_exceptions == [(631, 226)]
    assert two_point_exceptions == []
    assert 228 not in spectrum[631] and 404 not in spectrum[631]

    rows = []
    local_exceptions = []
    small_primes = {p for p in range(7, FULL_BOUND+1, 2) if is_prime(p)}
    extra_primes = {p for p, indices in spectrum.items() if min(indices) <= LOW_INDEX_BOUND}
    for p in sorted(small_primes | extra_primes):
        indices = spectrum.get(p, set())
        assert is_prime(p)
        bernoulli, _, _, inverse_factorials = kernels(p, p-2)
        assert indices == {s for s in range(4, p-2, 2) if bernoulli[s] == 0}
        tested = sorted(s for s in indices if p <= FULL_BOUND or s <= LOW_INDEX_BOUND)
        if not tested:
            continue
        group = nmod_poly([-1] + [0]*(p-2) + [1], p)
        for s in tested:
            ratio, same, orbit = finite_candidates(p, group, bernoulli, inverse_factorials, s)
            assert not orbit, (p, s, orbit)
            rows.append([p, s, len(ratio), len(same), len(orbit)])
            if same:
                local_exceptions.append({"p": p, "s": s, "ratio_v": ratio, "same_v": same})
    assert local_exceptions == [{"p": 631, "s": 226, "ratio_v": [630], "same_v": [630]}]
    full_primes = sorted(
        p for p, indices in spectrum.items() if p <= FULL_BOUND or max(indices) <= LOW_INDEX_BOUND
    )
    sources = (SOURCE, Path(__file__).name, "FIRST_CASE_SUPPORT_PIVOT_COMPATIBILITY.md",
               "first_case_support_bernoulli_kernel_checks.py", "teichmuller_depth_scan.py")
    result = {
        "spectrum_scan_bound": source["bound"],
        "spectrum_scan_irregular_primes": len(spectrum),
        "spectrum_scan_irregular_pairs": sum(map(len, spectrum.values())),
        "complementary_irregular_pairs": [],
        "special_parameters_full_spectrum": {
            "half_first_row_exceptions": half_exceptions,
            "two_point_first_row_exceptions": two_point_exceptions,
            "half_exceptions_remaining_after_next_row": [],
        },
        "selection": {"all_indices_for_p_at_most": FULL_BOUND,
                      "also_indices_at_most": LOW_INDEX_BOUND},
        "tested_pairs": len(rows),
        "tested_primes": len({p for p, _, _, _, _ in rows}),
        "independent_spectrum_prime_rows_through_full_bound": len(small_primes),
        "pairs_with_candidates_after_each_filter": [
            sum(row[column] > 0 for row in rows) for column in (2, 3, 4)
        ],
        "fully_tested_irregular_primes": len(full_primes),
        "fully_tested_primes_above_full_bound": [p for p in full_primes if p > FULL_BOUND],
        "row_columns": ["p", "s", "ratio_candidates", "same_parameter_candidates",
                        "whole_orbit_candidates"],
        "row_counts": rows,
        "same_parameter_exceptions": local_exceptions,
        "three_row_identity": verify_three_rows(),
        "example_631": check_example_631(),
        "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT/"first_case_support_pivot_checks.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"Verified {len(rows)} rows. {len(full_primes)} irregular primes have full coverage.")


if __name__ == "__main__":
    main()
