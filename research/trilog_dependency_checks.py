"""Coefficient-level tests for the cubic identity and its exact scope."""
from fractions import Fraction
from math import comb, gcd, isqrt
from pathlib import Path
import hashlib
import json

from exact_cyclotomic_checks import bernoulli

ROOT = Path(__file__).resolve().parent


def frac_mod(x, modulus):
    assert gcd(x.denominator, modulus) == 1
    return x.numerator * pow(x.denominator, -1, modulus) % modulus


def mul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] = (c[i + j] + x * y) % p
    return c


def poly(p, weight):
    return [0] + [pow(a, -weight, p) for a in range(1, p)]


def eval_poly(coeff, x, p):
    result = 0
    for c in reversed(coeff):
        result = (result * x + c) % p
    return result


def complement(coeff, p):
    result = [0] * len(coeff)
    for j, c in enumerate(coeff):
        for k in range(j + 1):
            result[k] = (result[k] + c * comb(j, k) * (-1) ** k) % p
    return result


def derivative(coeff, p):
    return [(i * coeff[i]) % p for i in range(1, len(coeff))]


def rank(matrix, p):
    a = [row[:] for row in matrix]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][j], -1, p)
        a[r] = [x * inv % p for x in a[r]]
        for i in range(r + 1, len(a)):
            t = a[i][j]
            a[i] = [(x - t * y) % p for x, y in zip(a[i], a[r])]
        r += 1
    return r


def orbit(v, p):
    inverse, other = pow(v, -1, p), pow(1 - v, -1, p)
    return {v, (1 - v) % p, inverse, other, (1 - inverse) % p, (1 - other) % p}


def orbit_relation_rank(p, v):
    representatives = [v, (1 - v) % p, (1 - pow(v, -1, p)) % p]
    values = {}
    for j, a in enumerate(representatives):
        basis = [0, 0, 0]
        basis[j] = 1
        values[a] = basis
        values[pow(a, -1, p)] = [(-x * pow(a, -1, p)) % p for x in basis]
    assert len(values) == 6
    matrix = []
    for w in orbit(v, p):
        z = (1 - pow(w, -1, p)) % p
        row = [(w * x + (1 - w) * y + w * w * (1 - w) * zc) % p
               for x, y, zc in zip(values[w], values[(1 - w) % p], values[z])]
        matrix.append(row)
    assert rank(matrix, p) == 1


def coefficient_case(p):
    assert all(p % q for q in range(2, isqrt(p) + 1))
    a, b, cpoly = [poly(p, s) for s in (1, 2, 3)]
    cp = complement(cpoly, p)
    constant = eval_poly(cpoly, p - 1, p)
    cubic = [x * pow(6, -1, p) % p for x in mul(mul(a, a, p), a, p)]
    cubic += [0] * (3 * p + 1 - len(cubic))
    raw = [0] * len(cubic)
    for j, c in enumerate(cpoly):
        raw[p + j] = (raw[p + j] + c) % p
    for j, c in enumerate(cp):
        raw[j] = (raw[j] + c) % p
        raw[p + j] = (raw[p + j] - c) % p
        raw[2 * p - j] = (raw[2 * p - j] + c) % p
        raw[3 * p - j] = (raw[3 * p - j] - c) % p
    corrected = raw[:]
    correction = 2 * constant * pow(3, -1, p) % p
    corrected[p] = (corrected[p] + correction) % p
    corrected[2 * p] = (corrected[2 * p] - correction) % p
    assert cubic == corrected
    assert all(x == 0 for x in derivative([(x - y) % p for x, y in zip(cubic, raw)], p))
    assert (cubic == raw) == (constant == 0)
    h1 = sum((Fraction(1, j) for j in range(1, p)), Fraction())
    h2 = sum((Fraction(1, j * j) for j in range(1, p)), Fraction())
    exact_cubic_p = (h1 * h1 - h2) / (2 * p)
    assert frac_mod(exact_cubic_p, p) == cubic[p] == correction
    bern = bernoulli(p - 3)[p - 3]
    bmod = frac_mod(bern, p)
    assert frac_mod(h2, p * p) == p * 2 * pow(3, -1, p) * bmod % (p * p)
    assert constant == -bmod * pow(2, -1, p) % p
    eq_count = generic_count = positive_equivalences = 0
    for v in range(2, p):
        orb = orbit(v, p)
        actual = all(eval_poly(b, w, p) == eval_poly(cpoly, w, p) == 0 for w in orb)
        reduced = all(x == 0 for x in (eval_poly(a, v, p), eval_poly(b, v, p),
                                       eval_poly(cpoly, v, p), eval_poly(cpoly, 1 - v, p), constant))
        assert actual == reduced
        eq_count += 1
        positive_equivalences += int(actual)
        if len(orb) == 6:
            orbit_relation_rank(p, v)
            generic_count += 1
    # Boundary multiplicities are actual polynomial tests; no hypothetical interior roots are invented.
    boundaries = []
    for d in range(1, min(4, p - 2) + 1):
        coeff = poly(p, d)
        assert coeff[0] == 0 and coeff[1] == 1
        work = coeff
        for j in range(d):
            assert eval_poly(work, 1, p) == 0
            work = derivative(work, p)
        assert eval_poly(work, 1, p) == p - 1
        boundaries.append(d)
    return {"p": p, "polynomial_coefficients_checked": len(cubic),
            "cubic_correction_coefficient": correction, "L3_minus_one": constant,
            "exact_harmonic_coefficient": str(exact_cubic_p),
            "orbit_equivalence_parameters_checked": eq_count,
            "orbit_equivalence_positive_cases": positive_equivalences,
            "six_point_rank_one_checks": generic_count,
            "boundary_multiplicity_weights": boundaries}


def selected_case(p):
    cpoly = poly(p, 3)
    c = eval_poly(cpoly, p - 1, p)
    q = (pow(2, p - 1, p * p) - 1) // p % p
    direct = eval_poly(cpoly, 2, p)
    predicted = (-q ** 3 * pow(3, -1, p) + 7 * c * pow(12, -1, p)) % p
    assert direct == predicted
    half = pow(2, -1, p)
    assert eval_poly(cpoly, half, p) == -half * direct % p
    return {"p": p, "q_p_2": q, "L3_minus_one": c, "L3_2": direct,
            "L3_half": eval_poly(cpoly, half, p), "special_orbit_passes_L2": q == 0,
            "special_orbit_passes_L2_L3": q == c == 0,
            "scope": "existing selected parameters; no new FLT coverage"}


def interior_double_log_roots():
    p = 1093
    b = poly(p, 2)
    rows = []
    for v in (2, 547, 1092):
        work = b
        derivatives = []
        for j in range(4):
            derivatives.append(eval_poly(work, v, p))
            work = derivative(work, p)
        assert derivatives[:3] == [0, 0, 0]
        assert derivatives[3] == pow(v * v * (1 - v), -1, p)
        rows.append({"p": p, "v": v, "L2_derivatives_0_through_3": derivatives})
    return rows


def compressed_pairing_system_case(p):
    # Compare exact truth values of the original and reduced systems, without claiming roots exist.
    values = [[eval_poly(poly(p, s), v, p) for s in range(p - 1)] for v in range(p)]
    c = values[p - 1][3]
    positive = 0
    for v in range(2, p):
        full_orbit = orbit(v, p)
        original = (all(values[w][s] == 0 for w in full_orbit for s in (2, 3, 4))
                    and all(values[w][m] * values[w][p - m] % p == 0
                            for w in full_orbit for m in range(2, p - 1)))
        three = {v, (1 - v) % p, (1 - pow(v, -1, p)) % p}
        reduced = (all(x == 0 for x in (c, values[v][1], values[v][2], values[v][3], values[(1 - v) % p][3]))
                   and all(values[w][4] == 0 for w in three)
                   and all(values[w][m] * values[w][p - m] % p == 0
                           for w in three for m in range(5, (p - 1) // 2 + 1)))
        assert original == reduced
        positive += int(original)
    return {"p": p, "parameters_checked": p - 2, "positive_cases": positive,
            "scope": "finite equivalence checks, not evidence that either system has a solution"}


def main():
    cases = [coefficient_case(p) for p in (5, 7, 11, 13, 19, 37, 59)]
    selected = [selected_case(p) for p in (7, 1093, 3511)]
    interior = interior_double_log_roots()
    compressed = [compressed_pairing_system_case(p) for p in (7, 11, 13, 19, 37)]
    names = ["TRILOG_DEPENDENCY_AUDIT.md", "trilog_dependency_checks.py",
             "exact_cyclotomic_checks.py", "POLYLOG_FUNCTIONAL_REDUCTION.md",
             "SPECTRAL_POSITION_OBSTRUCTION.md", "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md"]
    report = {"scope": "Finite polynomial identities and dependency checks; not an all-prime zero-exclusion theorem or complete FLT",
              "coefficient_cases": cases, "selected_special_orbits": selected,
              "actual_L2_triple_roots": interior,
              "compressed_core_equivalence_checks": compressed,
              "higher_interior_multiplicities_scope": "proved conditionally in the text; no actual L1..L4 common zero is claimed",
              "sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in names}}
    (ROOT / "trilog_dependency_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"polynomial_coefficients_checked": sum(c["polynomial_coefficients_checked"] for c in cases),
                      "orbit_equivalence_checks": sum(c["orbit_equivalence_parameters_checked"] for c in cases),
                      "six_point_relation_rank_checks": sum(c["six_point_rank_one_checks"] for c in cases),
                      "compressed_core_parameters_checked": sum(c["parameters_checked"] for c in compressed),
                      "selected_special_orbits": selected}, ensure_ascii=False))


if __name__ == "__main__":
    main()
