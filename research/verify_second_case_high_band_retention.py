"""Audit arbitrary-cardinality high-band retention and a three-index descent."""

import hashlib
import json
from itertools import combinations, product
from math import gcd
from pathlib import Path

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import bernoulli, isprime, primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_quadratic_character import complete_matrix
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum
from verify_second_case_two_weight_zero_correction import block_rows


def check_spectral_intervals():
    bands = lower = singular = 0
    for p in primerange(13, 602):
        n, h = p-1, (p-1)//2
        for R in range(1, (n-5)//8+1):
            assert n > 8*R+4
            E = {n-2*a for a in range(1, R+1)}
            OO = set(range(6, 4*R+3, 2))
            EE = {x % n for x in range(-4*R, -3, 2)}
            assert not EE & OO
            # The two ordinary polynomial intervals do not meet or wrap.
            assert 4*R+1 < h and 2*R-2 < 2*R+3
            assert 3*R-3 < h
            assert not E & {(x+2) % n for x in OO}
            if R < 6:
                assert h+R-6 > 3*R-3
            else:
                for j in range((R-6)//2+1):
                    u = (-5-2*j) % n
                    first, second = (-17-6*j) % n, (-9-2*j) % n
                    O = set(range(3, 2*R+2, 2))
                    assert first not in O and first != second and 7 % p
                    assert (-2+3*u) % n == first
                    singular += 1
            for t in range(2, R+2):
                assert not E & {(x+2*t) % n for x in OO}
                lower += 1
            bands += 1
    return {"high_band_intervals": bands, "lower_leading_intervals": lower,
            "nonzero_correction_monomials_excluded": singular}


def check_global_dichotomy():
    count = 0
    for p, R in ((17, 1), (23, 2), (31, 3)):
        ring = fmpz_mod_poly_ctx(p)
        Y = ring([0, 1])
        h = (p-1)//2
        target = Y**(R-1)
        for coefficients in product(range(p), repeat=R):
            Q = ring(list(coefficients))
            value = Q*(Q-target)
            reduced = value % (Y**h-1)
            assert bool(reduced) == bool(value)
            if not reduced:
                assert not Q or Q == target
            count += 1
    return count


def check_complete_zero_correction_blocks():
    count = 0
    for p in primerange(13, 102):
        n = p-1
        for R in range(1, (n-5)//8+1):
            E = {n-2*a for a in range(1, R+1)}
            for leading in range(1, R+2):
                S = n-2*leading
                for u in range(1, n, 2):
                    N = n//gcd(n, u+1)
                    degrees = [s for s in range(2, S+1, 2) if (s-S) % N == 0]
                    rows = block_rows(p, E, u, degrees)
                    rank = nmod_mat(rows, p).rank()
                    unit = [0]*len(degrees)
                    unit[degrees.index(S)] = 1
                    assert nmod_mat(rows+[unit], p).rank() == rank, (p, R, leading, u)
                    count += 1
    return count


def check_relative_congruence():
    count = 0
    for p in primerange(7, 102):
        modulus = p*p
        for k in range(2, p-2, 2):
            value = sum(a*pow(pow(a, p, modulus), k-p, modulus)
                        for a in range(1, p)) % modulus
            B = bernoulli(k)
            rhs = int(B.p)*pow(int(B.q)*k, -1, p) % p
            assert value % p == 0 and value//p == rhs, (p, k)
            count += 1
    return count


def three_profile_relation_rank(p, J):
    weights = sorted(set(J) | {p-k for k in J})
    columns = [(block, k) for block in range(3) for k in weights]
    moments = {k: [sum(pow(j, k+t, p) for j in range(1, p)) % p
                   for t in range(3)] for k in weights}
    rows = [[moments[k][0]*int(block == target) for block, k in columns]
            for target in range(3)]
    rows += [[moments[k][1]*(1 if block in (0, 1) else 0) for block, k in columns],
             [moments[k][1]*(1 if block == 0 else -1 if block == 2 else 0)
              for block, k in columns],
             [moments[k][2] for block, k in columns]]
    rank = nmod_mat(rows, p).rank()
    assert rank == int(p-3 in J)
    return len(columns)-rank


def check_complete_profile_dimensions():
    count = 0
    for p in primerange(11, 38):
        allowed = list(range(6, p-2, 2))
        for r in range(1, min(3, len(allowed))+1):
            for J in combinations(allowed, r):
                assert three_profile_relation_rank(p, J) == 6*r-int(p-3 in J)
                count += 1
    return count


def check_actual_three_index_example():
    p, ell = 34759, 347591
    n, e = p-1, (ell-1)//p
    assert isprime(p) and isprime(ell) and e == 10 and e % p
    J = bernoulli_indices(p)
    assert J == [28454, 31758, 34022]
    R = (n-min(J))//2
    assert R == 3152 and n > 8*R+4
    g = int(primitive_root(ell))
    xi = pow(g, e, ell)
    weights = [p-3]+J
    symbols = circular_symbols(p, ell, xi, tuple(-k for k in weights))
    assert [x[1] for x in symbols] == [31917, 28662, 2841, 1648]
    ring = fmpz_mod_poly_ctx(ell)
    X = ring([0, 1])
    wendt = (X**e-1).gcd((1-X)**e-1).monic()
    assert wendt == 1
    H = {pow(g, p*j, ell) for j in range(e)}
    assert not [(a, 1-a) for a in H if (1-a) % ell in H]
    relative = [relative_sum(p, k) for k in J]
    assert relative == [37229107527934, 12620732694126, 13833753527450]
    digits = [x//(p*p) for x in relative]
    assert all(0 < x < p for x in digits)
    # Three distinct nonzero characters can be checked on three generator powers.
    primitive = int(primitive_root(p))
    detection = [[symbols[j+1][1]*pow(pow(primitive, b, p), k, p) % p
                  for j, k in enumerate(J)] for b in range(len(J))]
    assert nmod_mat(detection, p).rank() == 3
    profile_dimension = three_profile_relation_rank(p, J)
    return {"p": p, "ell": ell, "e": e, "primitive_root_ell": g, "xi": xi,
            "irregular_indices": J, "band_width": R, "n": n, "required_strict_bound": 8*R+4,
            "symbols": dict(zip(weights, symbols)), "wendt_gcd_coefficients": [int(x) for x in wendt],
            "relative_sums_mod_p_cubed": dict(zip(J, relative)),
            "nonzero_relative_valuation_two_digits": dict(zip(J, digits)),
            "relative_class_number_valuation": 3,
            "class_valuation_scope": "Regular characters use the proved mod-p Bernoulli congruence; only the three irregular sums require mod-p^3 evaluation.",
            "three_by_three_detection_matrix": detection, "conjugate_detection_rank": 3,
            "full_even_and_odd_three_profile_dimension": profile_dimension,
            "geometric_sieve_codimension": 3*p-9-profile_dimension}


def check_outside_band_boundary():
    p, d, h = 59, 56, 29
    E = {d, h+3}
    R = (p-1-min(E))//2
    assert not p-1 > 8*R+4
    rows = complete_matrix(p, {0: p-1, d: 1},
                           {b: pow(b, h, p) for b in range(1, p)},
                           {b: 0 for b in range(1, p)})
    O = {(p-k) % (p-1) for k in E}
    for j, row in enumerate(rows):
        allowed = set() if j == 0 else E if j % 2 == 0 else O
        assert all(not value or k in allowed for k, value in enumerate(row))
    return {"p": p, "formal_even_spectrum": sorted(E), "band_width": R,
            "nonhigh_coordinate_exponent": h, "scope": "Formal profile, not an actual Fermat state."}


def main():
    result = {"spectral_intervals": check_spectral_intervals(),
              "ordinary_polynomial_dichotomy_checks": check_global_dichotomy(),
              "complete_zero_correction_degree_blocks": check_complete_zero_correction_blocks(),
              "relative_Bernoulli_congruences": check_relative_congruence(),
              "full_even_and_odd_three_profile_dimension_checks": check_complete_profile_dimensions(),
              "actual_three_index_descent": check_actual_three_index_example(),
              "outside_band_boundary": check_outside_band_boundary()}
    result["source_sha256"] = {
        name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
        for name in (Path(__file__).name, "verify_second_case_involution_descent.py",
                     "verify_second_case_sparse_dilation_seed.py",
                     "verify_second_case_quadratic_character.py",
                     "verify_second_case_two_weight_zero_correction.py")}
    path = Path(__file__).with_name("second_case_high_band_retention_checks.json")
    path.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items()
                      if k not in ("actual_three_index_descent", "source_sha256")}, indent=2))
    print("Verified the 34759 three-index seed, retention, class valuation and detection.")


if __name__ == "__main__":
    main()
