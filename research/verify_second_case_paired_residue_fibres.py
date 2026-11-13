"""Audit common two-character fibres, low-symbol repair and a finite descent."""

import hashlib
import json
from math import comb, gcd
from pathlib import Path

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import divisors, isprime, primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum
from verify_second_case_three_weight_square import check_fibre_polynomials


def admissible(N):
    return N > 12 and N//gcd(N, 5) > 3


def enclosing_spectrum(p, N):
    return {k for k in range(6, p-2, 2) if k % N in {N-2, 3}}


def full_matrix_with_high_positions(p, V, t, corrections):
    """Direct interpolation in both indices, including genuinely high columns."""
    n = p-1
    powers = [[pow(i, -j, p) for i in range(1, p)] for j in range(n)]
    values = [sum(a*pow(x, s, p) for s, a in V.items()) % p for x in range(p)]
    C = [[0]*n for _ in range(n)]
    for column, b in enumerate(range(1, p)):
        if t[b] == 0:
            assert corrections[b] == 0
            continue
        raw = [(values[b*(i-t[b]) % p]-values[b*i % p]
                +corrections[b]*int(i == t[b])) % p for i in range(1, p)]
        mean = -sum(raw) % p
        centered = [(a-mean) % p for a in raw]
        for j in range(n):
            C[j][column] = -sum(x*y for x, y in zip(centered, powers[j])) % p
    return [[-sum(x*y for x, y in zip(row, powers[k])) % p for k in range(n)]
            for row in C]


def check_moduli_and_lower_leading():
    count = 0
    excluded = []
    for N in range(13, 1001):
        if not admissible(N):
            excluded.append(N)
            continue
        residues = {N-2, 3}
        doubled = {(a+b) % N for a in residues for b in residues}
        assert not {(a-4) % N for a in residues} & doubled
        assert not {(a+4) % N for a in doubled} & residues
        assert all(s % N not in residues for s in (2, 4, -4))
        count += 1
    assert excluded == [15]
    return {"admissible_moduli": count, "excluded_moduli_in_range": excluded}


def check_circle_coefficient_blocks():
    blocks = coefficients = 0
    for p in primerange(17, 252):
        for N in divisors(p-1):
            if not admissible(N):
                continue
            groups = {}
            for s in range(2, p-2, 2):
                if s % N not in {N-2, 3}:
                    groups.setdefault(s % N, []).append(s)
            for degrees in groups.values():
                for tau in (1, 2):
                    rows = [[comb(s, leading-1)*pow(-tau, s-leading+1, p) % p
                             if s >= leading else 0 for s in degrees]
                            for leading in degrees]
                    assert nmod_mat(rows, p).rank() == len(degrees)
                    blocks += 1
                    coefficients += len(degrees)
    return {"triangular_blocks": blocks, "forced_zero_coefficients": coefficients}


def check_zero_restoration_and_high_fibres():
    checks = zeros = 0
    for p, N in ((17, 16), (29, 14), (53, 13), (101, 25), (137, 17), (211, 35)):
        n, D, alpha = p-1, 3, 2
        g = int(primitive_root(p))
        generator = pow(g, n//N, p)
        H = [pow(generator, j, p) for j in range(N)]
        assert len(set(H)) == N
        # Q(Y)=Y-1: restoration is tested on every zero, including five-point fibres.
        for b in H:
            Q = (pow(b, 5, p)-1) % p
            Delta = D*pow(b, -2, p) % p
            q = pow(b, -2, p)*Q % p
            a = alpha*q % p
            c = pow(b, -2, p)*pow(alpha, -1, p)*(Q-D) % p
            w = pow(b, -2, p)*pow(alpha, -2, p)*(Q-2*D) % p
            assert (a*c-q*(q-Delta)) % p == 0
            assert (a*a*w-q*q*(q-2*Delta)) % p == 0
            if q:
                t = q*pow(a, -1, p) % p
            else:
                assert a == 0 and c != 0
                t = -c*pow(Delta, -1, p) % p
                zeros += 1
            assert t == pow(alpha, -1, p)
            checks += 1
    return {"reconstructed_positions": checks, "restored_zero_positions": zeros}


def check_small_order_exception():
    p, N = 31, 15
    ring = fmpz_mod_poly_ctx(p)
    Y = ring([0, 1])
    A, Q, C, W = Y, ring([1]), ring([0]), -Y
    modulus = Y**3-1
    assert A*C == Q*(Q-1)
    assert (A*A*W-Q*Q*(Q-2)) % modulus == 0
    assert A*A*W != Q*Q*(Q-2)
    g = int(primitive_root(p))
    H = [pow(g, 2*j, p) for j in range(N)]
    coordinates = {pow(b, -5, p) for b in H}
    assert len(coordinates) == 3
    return {"p": p, "N": N, "order_of_Y": 3,
            "nonconstant_coordinate_values": sorted(coordinates),
            "scope": "Highest-four-coefficient fibre model only; not a full symbol matrix or Fermat state."}


def check_formal_families():
    result = []
    for p, N in ((101, 25), (137, 17), (211, 35)):
        assert isprime(p) and (p-1) % N == 0 and N % 2 == 1 and admissible(N)
        n, d = p-1, p-3
        E = enclosing_spectrum(p, N)
        O = {(1-k) % n for k in E}
        t = {b: (pow(b, N, p)+pow(b, 3*N, p)) % p for b in range(1, p)}
        high = sum(value == 0 for value in t.values())
        squares = sorted({value*value % p for value in t.values()})
        assert high > 0 if n//N % 4 == 0 else high == 0
        assert len(squares) > 1
        for L in (0, 1):
            corrections = {b: -L*pow(b, d, p) % p if t[b] else 0 for b in t}
            matrix = full_matrix_with_high_positions(p, {0: p-1, d: 1}, t, corrections)
            for j, row in enumerate(matrix):
                allowed = set() if j == 0 else E if j % 2 == 0 else O
                assert all(not value or k in allowed for k, value in enumerate(row))
            repaired = full_matrix_with_high_positions(p, {0: p-2, 2: 1, d: 1}, t, corrections)
            forbidden = (N+2) % n
            assert forbidden not in O and repaired[1][forbidden] == p-2
            result.append({"p": p, "N": N, "allowed_even_weights": sorted(E),
                           "allowed_weight_count": len(E), "quotient_order": n//N,
                           "high_positions": high, "coordinate_square_values": squares,
                           "correction_nonzero": bool(L),
                           "forbidden_frequency_after_V2": forbidden,
                           "forbidden_coefficient": p-2,
                           "scope": "Formal model; allowed weights are not asserted to be the actual irregular set."})
    return result


def check_actual_descent():
    p, N, ell, e, xi = 53279, 17, 426233, 8, 6561
    assert isprime(p) and isprime(ell) and ell == e*p+1 and (p-1) % N == 0
    J = bernoulli_indices(p)
    assert J == [1630, 49762]
    assert {k % N for k in J} == {N-2, 3}
    weights = [p-3, 2]+J
    symbols = circular_symbols(p, ell, xi, tuple(-k for k in weights))
    assert [s[1] for s in symbols] == [11437, 20791, 45586, 30839]
    ring = fmpz_mod_poly_ctx(ell)
    X = ring([0, 1])
    common = (X**e-1).gcd((1-X)**e-1).monic()
    assert common == 1
    relative = [relative_sum(p, k) for k in J]
    assert relative == [38057805232287, 149804173605093]
    digits = [s//(p*p) for s in relative]
    assert all(0 < d < p for d in digits)
    primitive = int(primitive_root(p))
    matrix = [[symbols[j+2][1]*pow(pow(primitive, b, p), k, p) % p
               for j, k in enumerate(J)] for b in range(2)]
    assert nmod_mat(matrix, p).rank() == 2
    return {"p": p, "N": N, "ell": ell, "e": e, "xi": xi,
            "irregular_indices": J, "full_enclosing_weight_count": (p-1)//N,
            "symbols": dict(zip(weights, symbols)),
            "wendt_gcd_coefficients": [int(c) for c in common],
            "relative_sums_mod_p_cubed": dict(zip(J, relative)),
            "relative_valuation_two_digits": dict(zip(J, digits)),
            "relative_class_number_valuation": 2, "detection_matrix": matrix,
            "arithmetic_scope": "The complete Bernoulli spectrum and standard mod-p congruence handle regular character sums; only the two irregular sums are evaluated mod p^3.",
            "candidate_provenance": {"paper": "https://arxiv.org/abs/1605.02398",
                                     "archive": "https://web.maths.unsw.edu.au/~davidharvey/research/twobillion.tar.bz2",
                                     "use": "Candidate discovery from the initial archive segment; the full spectrum at this exponent is independently recomputed."},
            "coverage_scope": "Alternative descent within existing continuous coverage."}


def main():
    result = {"moduli": check_moduli_and_lower_leading(),
              "ordinary_polynomial_lemma": check_fibre_polynomials(),
              "circle_coefficient_blocks": check_circle_coefficient_blocks(),
              "zero_restoration": check_zero_restoration_and_high_fibres(),
              "small_order_exception": check_small_order_exception(),
              "formal_families": check_formal_families(),
              "actual_descent": check_actual_descent()}
    names = (Path(__file__).name, "verify_second_case_three_weight_square.py",
             "verify_second_case_involution_descent.py",
             "verify_second_case_sparse_dilation_seed.py")
    result["source_sha256"] = {
        name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
        for name in names}
    path = Path(__file__).with_name("second_case_paired_residue_fibres_checks.json")
    path.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items()
                      if k not in ("formal_families", "actual_descent", "source_sha256")}, indent=2))
    print("Verified six full paired-residue models, their low-symbol repairs, and the 53279 descent.")


if __name__ == "__main__":
    main()
