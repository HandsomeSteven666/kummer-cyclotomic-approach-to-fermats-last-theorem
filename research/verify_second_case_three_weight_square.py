"""Audit sparse-square rigidity and the full quartic-character repair."""

import hashlib
import json
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd, lcm
from pathlib import Path
from random import Random

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_quadratic_character import complete_matrix
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum
from verify_second_case_support_matrix import check_relative_class_number
from verify_second_case_support_elimination import correction_witness, nonempty_subsets, validate_witness
from verify_second_case_two_weight_zero_correction import block_rows


def check_three_term_square():
    count = torsion = 0
    for p in primerange(53, 152):
        n = p-1
        for A in combinations(range(1, n, 2), 3):
            collisions = Counter((x+y) % n for x, y in combinations_with_replacement(A, 2))
            if sum(multiplicity == 1 for multiplicity in collisions.values()) <= 3:
                order_three = n % 3 == 0 and all((x-A[0]) % (n//3) == 0 for x in A)
                order_four = n % 4 == 0 and all((x-A[0]) % (n//4) == 0 for x in A)
                assert order_three or order_four, (p, A, collisions)
                torsion += 1
            count += 1
    return {"supports_checked": count, "small_torsion_cosets": torsion}


def check_two_term_square():
    count = candidates = 0
    for p in primerange(53, 202):
        n = p-1
        for x, y in combinations(range(1, n, 2), 2):
            delta = (y-x) % n
            if 2*delta % n == 0:
                continue
            E = {(2+2*x) % n, (2+x+y) % n, (2+2*y) % n}
            O = {(1-k) % n for k in E}
            if {x, y} <= O:
                candidates += 1
                if 3*delta % n:
                    if (y+1+2*x) % n:
                        assert (x+1+2*y) % n == 0
                        x, y = y, x
                    delta = (y-x) % n
                    assert O == {(x-delta) % n, x, y}
                    top = {(4+3*x+j*delta) % n for j in range(4)}
                    lower = {(x-2) % n, (y-2) % n}
                    assert not top <= O | lower, (p, x, y)
            count += 1
    return {"nonantipodal_pairs": count, "square_compatible_pairs": candidates}


def check_four_term_arcs():
    count = 0
    for M in range(7, 152):
        expected = {(3, M-2), (3, M-1), (2, M-1), (M-1, 0), (M-2, 0), (M-2, 1)}
        actual = set()
        for v, r in product(range(M), repeat=2):
            allowed = {0, 1, 2, (1-v) % M, (2-v) % M}
            if {(r+j) % M for j in range(4)} <= allowed:
                actual.add((v, r))
            count += 1
        assert actual == expected, (M, actual)
    integer_obstructions = [6*r-2-10*v for v, r in ((3, -2), (3, -1), (2, -1), (-1, 0), (-2, 0), (-2, 1))]
    assert integer_obstructions == [-44, -38, -28, 8, 18, 24]
    return {"cyclic_positions": count, "integer_obstructions": integer_obstructions}


def check_small_dilations():
    global_cases = fibre_cases = 0
    for p in primerange(197, 1001):
        n, h = p-1, (p-1)//2
        for u in range(1, n, 2):
            N = n//gcd(n, u+1)
            if lcm(N, 2) < 8:
                g = gcd(n, u)
                assert N in (1, 2, 3, 4, 6) and g <= 3
                assert p-4 > (6*g+1)*(6*g+2)//2-1
                global_cases += 1
        if h % 2 == 0:
            for u in range(1, h, 2):
                N = h//gcd(h, u+1)
                if lcm(N, 2) < 6:
                    assert N in (1, 2, 4) and gcd(u, h) == 1
                    assert p-4 > 9*10//2-1
                    fibre_cases += 1
    return {"global_small_orders": global_cases, "antipodal_fibre_small_orders": fibre_cases}


def check_antipodal_large_orders():
    count = survivors = 0
    for p in primerange(197, 402):
        h, d = (p-1)//2, p-3
        if h % 2:
            continue
        for x, z in product(range(1, h, 2), repeat=2):
            if x == z:
                continue
            u = (x+2) % h
            N = h//gcd(h, u+1)
            if lcm(N, 2) < 6:
                continue
            O = {x, z}
            E = {(1-a) % h for a in O}
            odd = {(d+j*u) % h for j in (1, 3, 5)}
            even = {(d+j*u) % h for j in (2, 4)}
            if odd <= O and even <= E:
                assert 2*u % h == 0 and u == h//2 and u % 2 == 1
                assert z == 3
                survivors += 1
            count += 1
    return {"leading_frequency_systems": count, "order_two_fibre_survivors": survivors}


def check_monomial_blocks():
    rng = Random(20261113)
    count = models = 0
    for p in (197, 199, 211, 229):
        n, d, h = p-1, p-3, (p-1)//2
        cases = set()
        allowed = list(range(6, d+1, 2))
        for _ in range(350):
            cases.add(tuple(sorted(rng.sample(allowed, 3))))
        if h % 2:
            for k in allowed[::5]:
                if k not in (d, h+3):
                    cases.add(tuple(sorted((d, h+3, k))))
        for E in cases:
            for k in E:
                u = (3-k) % n
                N = n//gcd(n, u+1)
                degrees = [s for s in range(2, d+1, 2) if (s-d) % N == 0]
                rows = block_rows(p, set(E), u, degrees)
                rank = nmod_mat(rows, p).rank()
                unit = [0]*len(degrees)
                unit[degrees.index(d)] = 1
                possible = nmod_mat(rows+[unit], p).rank() > rank
                expected = h % 2 == 1 and u == h and {d, h+3} <= set(E)
                assert possible == expected, (p, E, u)
                models += int(possible)
                count += 1
    return {"complete_degree_blocks": count, "quadratic_models": models}


def check_fibre_polynomials():
    count = models = 0
    for p in (5, 7, 11):
        ring = fmpz_mod_poly_ctx(p)
        linear = [ring([a, b]) for a, b in product(range(p), repeat=2) if a or b]
        for Q, A in product(linear, repeat=2):
            count += 1
            C, remainder = divmod(Q*(Q-1), A)
            if remainder or C.degree() > 1:
                continue
            W, remainder = divmod(Q*Q*(Q-2), A*A)
            if remainder or W.degree() > 1:
                continue
            assert (int(A[0])*int(Q[1])-int(A[1])*int(Q[0])) % p == 0
            models += 1
    return {"linear_pairs": count, "proportional_solutions": models}


def quartic_top_possible(p, A, B):
    n, u, d = p-1, (p-1)//4, p-3
    E = {d, (3+u) % n, (3-u) % n}
    O = {(1-k) % n for k in E}
    i = pow(int(primitive_root(p)), u, p)
    zs = [pow(i, a, p) for a in range(4)]
    ts = [(A*z+B*pow(z, 3, p)) % p for z in zs]
    if not all(ts):
        return None
    inv4 = pow(4, -1, p)
    powers = {r: [inv4*sum(pow(t, r, p)*pow(z, -k, p)
                           for z, t in zip(zs, ts)) % p for k in range(4)]
              for r in range(-1, 7)}
    degrees, qweights = (d, d-2, d-4), sorted(E)
    rows = []
    for j in range(n-1, d-7, -1):
        terms = {}
        for column, s in enumerate(degrees):
            if s > j:
                for k, coefficient in enumerate(powers[s-j]):
                    frequency = (s+k*u) % n
                    terms.setdefault(frequency, [0]*6)[column] += (-1)**(s-j)*comb(s, j)*coefficient
        for column, weight in enumerate(qweights, 3):
            for k, coefficient in enumerate(powers[d-j]):
                frequency = (weight+k*u) % n
                terms.setdefault(frequency, [0]*6)[column] += coefficient
        rows.extend(row for frequency, row in terms.items()
                    if frequency not in (E if j % 2 == 0 else O))
    rank = nmod_mat(rows, p).rank()
    return nmod_mat(rows+[[1, 0, 0, 0, 0, 0]], p).rank() > rank


def check_quartic_top_systems():
    count = constant_square = 0
    for p in (197, 229, 269):
        i = pow(int(primitive_root(p)), (p-1)//4, p)
        pairs = {(1, a) for a in list(range(35))+[i, p-i]}
        pairs.add((0, 1))
        for A, B in pairs:
            possible = quartic_top_possible(p, A, B)
            if possible is None:
                continue
            expected = (A*A+B*B) % p == 0
            assert possible == expected, (p, A, B, possible)
            count += 1
            constant_square += int(expected)
    return {"top_eight_systems": count, "constant_square_survivors": constant_square}


def check_quartic_lower_leading():
    count = 0
    for p in primerange(197, 5001):
        if p % 8 != 5:
            continue
        n, u = p-1, (p-1)//4
        E = {n-2, u+3, 3*u+3}
        assert 4 not in E and n-4 not in E
        residues = {-2 % u, 3 % u}
        doubled = {(x+y) % u for x in residues for y in residues}
        shifted = {(x-4) % u for x in residues}
        assert not doubled & shifted
        assert not {(x+4) % u for x in doubled} & residues
        count += 1
    return count


def check_complete_formal_profiles():
    result = []
    for p in (53, 101, 197):
        n, u, d = p-1, (p-1)//4, p-3
        E, O = {d, u+3, 3*u+3}, {3, u-2, 3*u-2}
        i = pow(int(primitive_root(p)), u, p)
        A, B = pow(1+i, -1, p), i*pow(1+i, -1, p) % p
        t = {b: (A*pow(b, u, p)+B*pow(b, 3*u, p)) % p for b in range(1, p)}
        assert all(t[b]*t[b] % p == 1 for b in t)
        for q0 in (0, 1, (-3) % p):
            correction = {b: -q0*pow(b, d, p) % p for b in range(1, p)}
            matrix = complete_matrix(p, {0: p-1, d: 1}, t, correction)
            for j, row in enumerate(matrix):
                allowed = set() if j == 0 else E if j % 2 == 0 else O
                assert all(not v or k in allowed for k, v in enumerate(row))
            repaired = complete_matrix(p, {0: p-2, 4: 1, d: 1}, t, correction)
            assert 4 not in E and repaired[2][4] == 6
            result.append({"p": p, "even_spectrum": sorted(E), "quartic_coefficients": [A, B],
                           "q_coefficient": q0, "correction_nonzero": bool(q0),
                           "forbidden_V4_frequency": 4, "forbidden_coefficient": 6})
    # A third weight allows V2 in a quadratic profile: V2 cannot replace V4 here.
    p, h, d = 199, 99, 196
    E = {d, h+3, h-1}
    matrix = complete_matrix(p, {0: p-2, 2: 1, d: 1},
                             {b: pow(b, h, p) for b in range(1, p)},
                             {b: 0 for b in range(1, p)})
    O = {(p-k) % (p-1) for k in E}
    for j, row in enumerate(matrix):
        allowed = set() if j == 0 else E if j % 2 == 0 else O
        assert all(not v or k in allowed for k, v in enumerate(row))
    return {"quartic_full_matrices": result,
            "V2_nonzero_quadratic_boundary": {"p": p, "even_spectrum": sorted(E), "V2": 1, "V4": 0}}


def check_actual_descent():
    p, ell, xi = 491, 983, 25
    J = bernoulli_indices(p)
    assert J == [292, 336, 338]
    witnesses = []
    for support in nonempty_subsets(J):
        witness = correction_witness(p, J, support)
        assert witness is not None
        witness = {"support": support, **witness}
        validate_witness(p, J, witness, True)
        witnesses.append(witness)
    symbols = circular_symbols(p, ell, xi, tuple(-k for k in [p-3, 4]+J))
    assert [x[1] for x in symbols] == [231, 176, 254, 121, 269]
    ring = fmpz_mod_poly_ctx(ell)
    X = ring([0, 1])
    assert (X*X-1).gcd((1-X)**2-1) == 1
    cls = check_relative_class_number(p, J)
    assert cls["relative_class_number_valuation"] == 3
    assert [relative_sum(p, k) for k in J] == [94262671, 86789160, 111379422]
    digits = [x[1] for x in symbols[2:]]
    assert nmod_mat([[digit*pow(b, k, p) % p for k, digit in zip(J, digits)]
                     for b in range(1, p)], p).rank() == 3
    return {"p": p, "ell": ell, "e": 2, "xi": xi, "irregular_indices": J,
            "correction_witnesses": witnesses, "symbols": dict(zip([p-3, 4]+J, symbols)),
            "relative_class_number": cls, "conjugate_detection_rank": 3,
            "scope": "Already covered exponent; no new continuous exponent range."}


def main():
    result = {"three_term_square": check_three_term_square(),
              "two_term_square": check_two_term_square(),
              "four_term_arcs": check_four_term_arcs(),
              "small_dilations": check_small_dilations(),
              "antipodal_fibres": check_antipodal_large_orders(),
              "monomial_blocks": check_monomial_blocks(),
              "quartic_fibre_polynomials": check_fibre_polynomials(),
              "quartic_top_systems": check_quartic_top_systems(),
              "quartic_lower_leading_and_regular_separator_checks": check_quartic_lower_leading(),
              "formal_profiles": check_complete_formal_profiles(),
              "actual_descent": check_actual_descent()}
    result["source_sha256"] = {
        name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
        for name in (Path(__file__).name, "verify_second_case_support_elimination.py",
                     "verify_second_case_quadratic_character.py",
                     "verify_second_case_two_weight_zero_correction.py",
                     "verify_second_case_sparse_dilation_seed.py",
                     "verify_second_case_support_matrix.py",
                     "verify_second_case_involution_descent.py")}
    path = Path(__file__).with_name("second_case_three_weight_square_checks.json")
    path.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items()
                      if k not in ("formal_profiles", "actual_descent", "source_sha256")}, indent=2))
    print("Verified full quartic profiles, V4 repair and the 491 three-direction descent.")


if __name__ == "__main__":
    main()
