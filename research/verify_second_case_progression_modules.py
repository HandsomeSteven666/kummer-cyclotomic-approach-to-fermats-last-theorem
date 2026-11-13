"""Audit polynomial coordinate reduction and arithmetic-progression fibres."""

import hashlib
import json
from itertools import product
from math import comb, gcd
from pathlib import Path

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import divisors, isprime, primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_paired_residue_fibres import full_matrix_with_high_positions
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum


def admissible(N, m):
    return gcd(m, N) == 1 and N//gcd(N, 5) > 3*m and N > m*m+12*m


def residues(N, m):
    delta = 5*pow(m, -1, N) % N
    return delta, {(-2+j*delta) % N for j in range(m+1)}


def check_polynomial_reduction():
    records = []
    for p, m in ((5, 1), (5, 2), (7, 2), (5, 3)):
        ring = fmpz_mod_poly_ctx(p)
        polynomials = [ring(list(coefficients))
                       for coefficients in product(range(p), repeat=m+1) if any(coefficients)]
        pairs = solutions = nonconstant = 0
        for Q, A in product(polynomials, repeat=2):
            pairs += 1
            C, rem = divmod(Q*(Q-1), A)
            if rem or C.degree() > m:
                continue
            W, rem = divmod(Q*Q*(Q-2), A*A)
            if rem or W.degree() > m:
                continue
            T, rem = divmod(Q, A)
            assert not rem
            assert C == (Q-1)*T and W == (Q-2)*T*T
            assert T.degree() <= m//3
            if Q.degree() > 0:
                assert Q.degree()+2*T.degree() <= m
            nonconstant += int(T.degree() > 0)
            solutions += 1
        assert nonconstant == 0 if m <= 2 else nonconstant > 0
        records.append({"p": p, "degree_bound": m, "pairs": pairs,
                        "solutions": solutions, "nonconstant_coordinate_solutions": nonconstant})
    return records


def check_noncollision_bounds():
    modules = terms = lower = 0
    for m in range(1, 21):
        for N in range(m*m+12*m+1, m*m+12*m+41):
            if not admissible(N, m):
                continue
            delta, K = residues(N, m)
            assert len(K) == m+1 and { (1-k) % N for k in K } == K
            for L in range(1, m//2+1):
                qdegrees = [0]+list(range(L, m-2*L+1))
                for qdegree in qdegrees:
                    h = (m-qdegree)//L+1
                    top = qdegree+h*L
                    assert m < top <= m+L and top < N//gcd(N, 5)
                    for r in range(1, (h-1)//2+1):
                        for j in range((h-2*r)*L+1):
                            obstruction = 5*(top-j)+2*m*r
                            assert 0 < obstruction < N
                            assert (delta*(top-j)+2*r) % N
                            terms += 1
            twice = {(a+b) % N for a in K for b in K}
            step = 2 if m % 5 else 4
            S = -2*step % N
            assert not {(S+k) % N for k in K} & twice
            assert all(s % N not in K for s in (4, -4, -6, -8))
            assert (2 % N in K) == (m % 5 == 0)
            lower += 1
            modules += 1
    return {"modules": modules, "forbidden_leading_collisions": terms,
            "lower_leading_separations": lower}


def check_binomial_rows():
    count = 0
    for p in primerange(31, 252):
        d = p-3
        for h in range(1, min(15, d-1)+1):
            for r in range((h-1)//2+1):
                coefficient = (-1)**(h-2*r)*comb(d-2*r, h-2*r) % p
                assert coefficient == comb(h+2, 2*r+2) % p
                count += 1
    return count


def check_regular_weight_character_separation():
    count = 0
    for p in primerange(31, 1001):
        n = p-1
        for N in divisors(n):
            for m in range(1, 11):
                if not admissible(N, m):
                    continue
                _, K = residues(N, m)
                # Character projectors separate the three regular zero/detector lines.
                targets = [n-4, n-6, n-8]
                assert len(set(targets)) == 3 and all(k % N not in K for k in targets)
                for target in targets:
                    for k in range(2, n, 2):
                        if k % N in K:
                            assert k != target
                count += 1
    return count


def check_higher_row_boundary():
    p, N, m, D = 283, 47, 3, 1
    assert isprime(p) and admissible(N, m) and (p-1) % N == 0
    delta, K = residues(N, m)
    g = int(primitive_root(p))
    H = [pow(g, (p-1)//N*j, p) for j in range(N)]
    coordinates = set()
    for b in H:
        Y = pow(b, delta, p)
        a, q = pow(b, -2, p), pow(b, -2, p)*Y % p
        c = pow(b, -2, p)*Y*(Y-D) % p
        w = pow(b, -2, p)*Y*Y*(Y-2*D) % p
        Delta = D*pow(b, -2, p) % p
        assert (a*c-q*(q-Delta)) % p == 0
        assert (a*a*w-q*q*(q-2*Delta)) % p == 0
        coordinates.add(Y)
    forbidden = 4*delta % N
    assert len(coordinates) == N and (-2+forbidden) % N not in K
    assert forbidden != (delta-2) % N
    return {"p": p, "N": N, "degree_bound": m, "coordinate_value_count": N,
            "forbidden_relative_frequency_in_next_row": forbidden,
            "scope": "Highest-four-coefficient fibre model; the next relevant full row excludes it."}


def check_full_models():
    records = []
    for p, N, m, middle in ((59, 29, 2, 44), (131, 65, 4, 18), (283, 47, 3, 64), (311, 31, 2, 16), (349, 87, 5, 2)):
        assert isprime(p) and admissible(N, m) and (p-1) % N == 0
        delta, K = residues(N, m)
        d, n = p-3, p-1
        E = {k for k in range(6, d+1, 2) if k % N in K}
        O = {(1-k) % n for k in E}
        V = {0: p-2, d: 1, middle: 1}
        t = {b: pow(b, N, p) for b in range(1, p)}
        for correction_scale in (0, 1):
            corrections = {b: -correction_scale*pow(b, d, p) % p for b in t}
            matrix = full_matrix_with_high_positions(p, V, t, corrections)
            for j, row in enumerate(matrix):
                allowed = set() if j == 0 else E if j % 2 == 0 else O
                assert all(not v or k in allowed for k, v in enumerate(row)), (p, j)
            repaired_V = {**V, 0: p-3, 4: 1}
            repaired = full_matrix_with_high_positions(p, repaired_V, t, corrections)
            assert (N+4) % n not in O and repaired[3][(N+4) % n] == p-4
            records.append({"p": p, "N": N, "degree_bound": m, "delta": delta,
                            "residues": sorted(K), "allowed_even_weight_count": len(E),
                            "extra_circle_degree": middle, "V2_nonzero": middle == 2,
                            "correction_nonzero": bool(correction_scale),
                            "forbidden_frequency_after_V4": (N+4) % n,
                            "forbidden_coefficient": p-4,
                            "scope": "Full formal symbol model, not an actual Fermat state."})
    return records


def check_actual_descent():
    p, N, m, ell, e, xi = 9829, 351, 10, 39317, 4, 16
    assert isprime(p) and isprime(ell) and ell == e*p+1
    assert admissible(N, m) and (p-1) % N == 0
    delta, K = residues(N, m)
    J = bernoulli_indices(p)
    assert J == [4562, 7548] and all(k % N in K for k in J)
    weights = [p-3, 4]+J
    symbols = circular_symbols(p, ell, xi, tuple(-k for k in weights))
    assert [s[1] for s in symbols] == [1626, 1321, 347, 7191]
    ring = fmpz_mod_poly_ctx(ell)
    X = ring([0, 1])
    common = (X**e-1).gcd((1-X)**e-1).monic()
    assert common == 1
    relative = [relative_sum(p, k) for k in J]
    assert relative == [897886285854, 262970354002]
    digits = [s//(p*p) for s in relative]
    assert all(0 < d < p for d in digits)
    primitive = int(primitive_root(p))
    matrix = [[symbols[j+2][1]*pow(pow(primitive, b, p), k, p) % p
               for j, k in enumerate(J)] for b in range(2)]
    assert nmod_mat(matrix, p).rank() == 2
    return {"p": p, "N": N, "degree_bound": m, "delta": delta,
            "residues": sorted(K), "irregular_indices": J,
            "symbols": dict(zip(weights, symbols)), "wendt_gcd_coefficients": [int(c) for c in common],
            "relative_sums_mod_p_cubed": dict(zip(J, relative)),
            "nonzero_relative_valuation_two_digits": dict(zip(J, digits)),
            "relative_class_number_valuation": 2, "detection_matrix": matrix,
            "scope": "Regular character sums use the full Bernoulli spectrum and mod-p congruence; alternative descent in existing coverage."}


def main():
    result = {"polynomial_reduction": check_polynomial_reduction(),
              "noncollision_bounds": check_noncollision_bounds(),
              "binomial_coefficient_rows": check_binomial_rows(),
              "regular_weight_character_separation": check_regular_weight_character_separation(),
              "highest_four_boundary": check_higher_row_boundary(),
              "full_formal_models": check_full_models(), "actual_descent": check_actual_descent()}
    names = (Path(__file__).name, "verify_second_case_paired_residue_fibres.py",
             "verify_second_case_involution_descent.py", "verify_second_case_sparse_dilation_seed.py")
    result["source_sha256"] = {
        name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
        for name in names}
    path = Path(__file__).with_name("second_case_progression_modules_checks.json")
    path.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items()
                      if k not in ("full_formal_models", "actual_descent", "source_sha256")}, indent=2))
    print("Verified ten full progression models, their V4 repairs and the 9829 descent.")


if __name__ == "__main__":
    main()
