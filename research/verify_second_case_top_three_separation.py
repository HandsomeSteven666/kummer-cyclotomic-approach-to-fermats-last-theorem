"""Audit lower-leading retention and the top-three separator argument.

Finite checks audit the unbounded proofs in SECOND_CASE_TOP_THREE_SEPARATION.md;
they do not establish existence of integer seeds for arbitrary exponents.
"""

import hashlib
import json
from itertools import combinations
from math import comb, gcd
from pathlib import Path
from random import Random

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import divisors, isprime, primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum
from verify_second_case_support_matrix import completed_coefficients, check_relative_class_number
from verify_second_case_two_weight_zero_correction import block_rows


def coordinates_free(rows, p, columns, dimension):
    rank = nmod_mat(rows, p).rank()
    for column in columns:
        unit = [0]*dimension
        unit[column] = 1
        if nmod_mat(rows+[unit], p).rank() == rank:
            return False
    return True


def check_lower_leading_identities():
    rng = Random(20261113)
    count = 0
    for p in (37, 59, 73, 101):
        n, S = p-1, p-5
        for _ in range(40):
            V = [rng.randrange(p) if j % 2 == 0 and j <= S else 0
                 for j in range(p-2)]
            V[S] = rng.randrange(1, p)
            b, t, correction = rng.randrange(1, p), rng.randrange(1, p), rng.randrange(p)
            C = completed_coefficients(p, V, b, t, correction)
            a, q, c, w, e, f = [C[j] for j in range(n-1, n-7, -1)]
            D = S*V[S]*pow(b, S, p) % p
            assert all(x % p == 0 for x in (
                q-a*t, c-q*t, w-q*t*t,
                e-q*t**3+D*t, f-q*t**4+3*D*t*t,
                q*q-a*c, a*a*w-q**3, c*c-q*w, D*q-c*c+a*e))
            count += 1
    return count


def correction_rows(p, modulus, k, u):
    n, S = p-1, p-5
    m = (1-k) % modulus
    v = (k-2*u) % modulus
    rows = []
    for j in range(n-1, n-7, -1):
        terms = {}
        if S > j:
            terms.setdefault((S+u*(S-j)) % modulus, [0, 0])[0] = (-1)**(S-j)*comb(S, j)
        terms.setdefault((v-u*j) % modulus, [0, 0])[1] -= 1
        rows.extend(row for frequency, row in terms.items()
                    if frequency != (k if j % 2 == 0 else m))
    return rows


def check_fibres():
    count = 0
    for p in primerange(59, 252):
        for N in divisors(p-1):
            for k in range(N):
                u = (2*k-1) % N
                possible = coordinates_free(correction_rows(p, N, k, u), p, (0, 1), 2)
                expected = 18 % N == 0 and (k+4) % N == 0
                assert possible == expected, (p, N, k)
                count += 1
    return count


def check_two_term_arcs():
    count = 0
    for M in range(4, 151):
        for r in range(M):
            fits = {r, (r+1) % M} <= {0, 1, 2}
            assert fits == (r in (0, 1))
            count += 1
    return count


def check_monomial_corrections():
    count = 0
    for p in primerange(59, 152):
        n, S = p-1, p-5
        for pair in combinations([k for k in range(6, p-2, 2) if k != S], 2):
            E, O = set(pair), {p-k for k in pair}
            for k in pair:
                for m in O:
                    u = (k-m) % n
                    # Use both actual allowed frequencies, rather than a fibre relaxation.
                    rows = []
                    for j in range(n-1, n-7, -1):
                        terms = {}
                        if S > j:
                            terms.setdefault((S+u*(S-j)) % n, [0, 0])[0] = (-1)**(S-j)*comb(S, j)
                        terms.setdefault((k-2*u-u*j) % n, [0, 0])[1] -= 1
                        rows.extend(row for frequency, row in terms.items()
                                    if frequency not in (E if j % 2 == 0 else O))
                    assert not coordinates_free(rows, p, (0, 1), 2), (p, pair, k, m)
                    count += 1
    return count


def check_zero_correction_monomials():
    count = small_orders = 0
    for p in primerange(59, 152):
        n, S = p-1, p-5
        for pair in combinations([k for k in range(6, p-2, 2) if k != S], 2):
            E = set(pair)
            for k in pair:
                u = (p-k-S) % n
                N = n//gcd(n, u+1)
                degrees = [s for s in range(2, S+1, 2) if (s-S) % N == 0]
                rows = block_rows(p, E, u, degrees)
                assert not coordinates_free(rows, p, (degrees.index(S),), len(degrees)), (p, pair, u)
                if N in (1, 2, 4):
                    assert gcd(u, n) == 1
                    small_orders += 1
                count += 1
    return {"complete_degree_block_systems": count, "small_dilation_orders": small_orders}


def check_antipodal_fibres():
    count = 0
    for p in primerange(59, 1001):
        n, S, h = p-1, p-5, (p-1)//2
        if h % 2:
            continue
        assert h > 24 and 24 % h
        for k in range(6, p-2-h, 2):
            E = {k, k+h}
            if S in E:
                continue
            m, u = (1-k) % h, (1-k-S) % h
            rows = []
            for j in (S-1, S-2, S-3):
                terms = {}
                for column, s in enumerate((S, S-2)):
                    if s > j:
                        terms.setdefault((s+u*(s-j)) % h, [0, 0])[column] = (-1)**(s-j)*comb(s, j)
                rows.extend(row for frequency, row in terms.items()
                            if frequency != (k % h if j % 2 == 0 else m))
            assert not coordinates_free(rows, p, (0,), 2), (p, k)
            count += 1
    return count


def check_top_pair():
    count = 0
    for p in primerange(23, 2001):
        n = p-1
        E, O = {n-4, n-2}, {3, 5}
        OO = {(a+b) % n for a in O for b in O}
        EE = {(a+b) % n for a in E for b in E}
        assert not EE & OO
        for S in (n-4, n-6):
            assert not {(a-S) % n for a in OO} & E
            count += 1
    return count


def actual_certificate(p, ell, expected_digits):
    e = (ell-1)//p
    assert isprime(p) and isprime(ell) and ell == e*p+1 and e % p
    J = bernoulli_indices(p)
    assert J == ([32] if p == 37 else [62, 110])
    g = int(primitive_root(ell))
    xi = pow(g, e, ell)
    weights = list(dict.fromkeys([2, p-3, p-5]+J))
    symbols = circular_symbols(p, ell, xi, tuple(-k for k in weights))
    digits = {k: value[1] for k, value in zip(weights, symbols)}
    assert digits == expected_digits
    assert digits[p-3] == 0 and digits[p-5] and all(digits[k] for k in J)
    ring = fmpz_mod_poly_ctx(ell)
    X = ring([0, 1])
    common = (X**e-1).gcd((1-X)**e-1).monic()
    assert common == (ring([1]) if p == 37 else X*X-X+1)
    H = {pow(g, p*j, ell) for j in range(e)}
    pairs = [(a, (1-a) % ell) for a in sorted(H) if (1-a) % ell in H]
    assert len(pairs) == common.degree()
    assert all(a*b % ell == 1 and (a*a-a+1) % ell == 0 for a, b in pairs)
    cls = check_relative_class_number(p, J)
    assert [cls["irregular_sums"][k] for k in J] == [relative_sum(p, k) for k in J]
    detection = nmod_mat([[digits[k]*pow(b, k, p) % p for k in J]
                          for b in range(1, p)], p).rank()
    assert detection == len(J)
    return {"p": p, "ell": ell, "e": e, "primitive_root": g, "xi": xi,
            "irregular_indices": J, "symbols": dict(zip(weights, symbols)),
            "wendt_gcd_coefficients": [int(x) for x in common],
            "wendt_pairs": pairs, "relative_class_number": cls,
            "conjugate_detection_rank": detection,
            "retention_branch": "top_pair" if p == 37 else "regular_weight_p_minus_5"}


def main():
    checks = {
        "independent_interpolation_identity_checks": check_lower_leading_identities(),
        "nonzero_correction_fibres": check_fibres(),
        "two_term_cyclic_arcs": check_two_term_arcs(),
        "monomial_correction_systems": check_monomial_corrections(),
        "zero_correction": check_zero_correction_monomials(),
        "antipodal_fibre_systems": check_antipodal_fibres(),
        "top_pair_disjointness_checks": check_top_pair(),
        "actual_certificates": [
            actual_certificate(37, 2591, {2: 9, 34: 0, 32: 11}),
            actual_certificate(157, 128113, {2: 45, 154: 0, 152: 101, 62: 14, 110: 83})],
        "scope": "No general integer-seed existence theorem; no new exponent coverage.",
    }
    checks["source_sha256"] = {
        name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
        for name in (Path(__file__).name, "verify_second_case_support_matrix.py",
                     "verify_second_case_two_weight_zero_correction.py",
                     "verify_second_case_sparse_dilation_seed.py",
                     "verify_second_case_involution_descent.py")}
    destination = Path(__file__).with_name("second_case_top_three_separation_checks.json")
    destination.write_text(json.dumps(checks, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in checks.items()
                      if k not in ("actual_certificates", "source_sha256")}, indent=2))
    print("Verified the 37 and 157 lower-leading seed, retention and detection certificates.")


if __name__ == "__main__":
    main()
