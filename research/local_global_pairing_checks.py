"""Finite checks for local-global bridge formulas, not Hilbert-symbol computation."""
from math import factorial, isqrt
from fractions import Fraction
from pathlib import Path
import hashlib
import json

from first_case_log_checks import mul, inverse, log_one

ROOT = Path(__file__).resolve().parent


def prime(p):
    return p >= 2 and all(p % a for a in range(2, isqrt(p) + 1))


def horner(coefficients, t, p):
    total = 0
    for c in reversed(coefficients):
        total = (total * t + c) % p
    return total


def cumulant_polynomials(p):
    polynomials = [[], [0, 1]]
    for n in range(1, p - 2):
        old = polynomials[-1]
        new = [0] * (len(old) + 1)
        for j in range(1, len(old)):
            new[j] = (new[j] + j * old[j]) % p
            new[j + 1] = (new[j + 1] - j * old[j]) % p
        polynomials.append(new)
    return polynomials


def all_polylogs(p, v):
    result = [0] * (p - 1)
    for a in range(1, p):
        term, step = pow(v, a, p), pow(a, -1, p)
        for s in range(p - 1):
            result[s] = (result[s] + term) % p
            term = term * step % p
    return result


def rank_mod(matrix, p):
    if not matrix:
        return 0
    a = [row[:] for row in matrix]
    rank = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(rank, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][j], -1, p)
        a[rank] = [x * inv % p for x in a[rank]]
        for i in range(rank + 1, len(a)):
            c = a[i][j]
            a[i] = [(x - c * y) % p for x, y in zip(a[i], a[rank])]
        rank += 1
    return rank


def small_case(p):
    assert prime(p)
    polys = cumulant_polynomials(p)
    fac_inv = [pow(factorial(n), -1, p) for n in range(p - 1)]
    point_roots = []
    bridges = 0
    dimensions = []
    for t in range(2, p):
        values = [0] + [horner(polys[n], t, p) for n in range(1, p - 1)]
        exp = fac_inv[:]
        beta = [1] + [t * c % p for c in exp[1:]]
        phase = [pow(-t, n, p) * c % p for n, c in enumerate(fac_inv)]
        w = mul(beta, phase, p)
        direct_w_log = log_one(w, p)
        predicted = [0, 0] + [values[n] * fac_inv[n] % p for n in range(2, p - 1)]
        assert direct_w_log == predicted
        conjugate = [c if n % 2 == 0 else -c % p for n, c in enumerate(w)]
        u = mul(conjugate, inverse(w, p), p)
        direct_u_log = log_one(u, p)
        predicted_u = [(-2 * c if n % 2 else 0) % p for n, c in enumerate(predicted)]
        assert direct_u_log == predicted_u
        odd = [n for n in range(3, p - 1, 2) if values[n]]
        matrix = [[direct_u_log[n] * pow(i, n, p) % p for i in range(1, p)]
                  for n in range(3, p - 1, 2)]
        assert rank_mod(matrix, p) == len(odd)
        dimensions.append(len(odd))
        v = t * pow(t - 1, -1, p) % p
        logs = all_polylogs(p, v)
        for n in range(2, p - 1):
            assert values[n] == -(1 - t) * logs[p - n] % p
            assert values[n] * values[p - n] % p == (1 - t) ** 2 * logs[n] * logs[p - n] % p
            bridges += 1
        if all(values[n] * values[p - n] % p == 0 for n in range(2, p - 1)):
            point_roots.append(v)
    # This is a finite parameter check, not an assertion that arbitrary t comes from a Fermat solution.
    def orbit(v):
        i, j = pow(v, -1, p), pow(1 - v, -1, p)
        return {v, (1 - v) % p, i, j, (1 - i) % p, (1 - j) % p}
    full = sorted(v for v in point_roots if orbit(v) <= set(point_roots))
    assert p - 1 in point_roots
    bern = [Fraction(1)]
    from math import comb
    for k in range(1, p - 2):
        bern.append(-sum((comb(k + 1, j) * bern[j] for j in range(k)), Fraction()) / (k + 1))
    b = bern[p - 3]
    b_mod = b.numerator * pow(b.denominator, -1, p) % p
    alternating = sum(pow(p - 1, a, p) * pow(a, -3, p) for a in range(1, p)) % p
    assert alternating == -b_mod * pow(2, -1, p) % p
    return {"p": p, "parameters_checked": p - 2, "all_parity_bridge_checks": bridges,
            "pointwise_pairing_parameter_roots": sorted(point_roots),
            "complete_orbit_pairing_roots": full,
            "odd_detector_rank_range": [min(dimensions), max(dimensions)],
            "B_p_minus_3_mod_p": b_mod, "L3_minus_one": alternating}


def abstract_twisted_pairing(p):
    # A normal form for the stated duality: this does NOT compute actual Hilbert symbols.
    characters = list(range(2, p - 1))
    matrix = [[0 for _ in characters] for _ in characters]
    for i, m in enumerate(characters):
        j = characters.index(p - m)
        matrix[i][j] = 1 if m < p - m else p - 1
    assert rank_mod(matrix, p) == p - 3
    for a in range(1, p):
        for i, m in enumerate(characters):
            for j, n in enumerate(characters):
                assert pow(a, m + n, p) * matrix[i][j] % p == a * matrix[i][j] % p
    return {"p": p, "dimension": p - 3, "nondegenerate": True,
            "twist_character": 1, "scope": "abstract normal form; not actual symbol values"}


def selected_1093():
    p = 1093
    rows = []
    for v in (2, 547, 1092):
        logs = all_polylogs(p, v)
        for s in (2, 3, 4, p - 3):
            direct = sum(pow(v, a, p) * pow(a, -s, p) for a in range(1, p)) % p
            assert logs[s] == direct
        violations = [m for m in range(2, p - 1) if logs[m] * logs[p - m] % p]
        if v == p - 1:
            assert not violations
        else:
            assert 3 in violations
        rows.append({"v": v, "L2": logs[2], "L3": logs[3], "L4": logs[4],
                     "L1090": logs[p - 3], "L3_L1090": logs[3] * logs[p - 3] % p,
                     "violating_ordered_weight_pairs": len(violations)})
    return {"p": p, "scope": "existing finite L2 candidate orbit, not a Fermat solution", "rows": rows}


def main():
    cases = [small_case(p) for p in (5, 7, 11, 13, 19, 37)]
    normal_forms = [abstract_twisted_pairing(p) for p in (5, 7, 11, 13)]
    selected = selected_1093()
    names = ["FIRST_CASE_LOCAL_GLOBAL_PAIRING.md", "local_global_pairing_checks.py",
             "first_case_log_checks.py", "FIRST_CASE_ORBIT_RANK.md"]
    report = {"scope": "Exact finite formula checks; no class number, actual Hilbert symbol, global reciprocity theorem or complete FLT is machine-verified here",
              "small_prime_cases": cases, "abstract_pairing_normal_forms": normal_forms,
              "selected_1093": selected,
              "sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in names}}
    (ROOT / "local_global_pairing_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"normalized_log_parameter_checks": sum(c["parameters_checked"] for c in cases),
                      "all_parity_bridges_checked": sum(c["all_parity_bridge_checks"] for c in cases),
                      "small_prime_orbit_roots": [[c["p"], c["complete_orbit_pairing_roots"]] for c in cases],
                      "abstract_normal_forms": len(normal_forms), "selected_1093": selected}, ensure_ascii=False))


if __name__ == "__main__":
    main()
