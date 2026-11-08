"""Verify all finite exceptions to the length bound for e <= 10*p."""

import hashlib
import json
from collections import Counter
from math import isqrt
from pathlib import Path

from flint import fmpz_mod_poly_ctx

from second_case_cusp_two_ratio_checks import split_ratios
from second_case_split_two_wrap_checks import prime as trial_prime, surviving_polynomial


ROOT = Path(__file__).resolve().parent
SLOPE = 10


def prime_flags(bound):
    flags = bytearray(b"\x01") * (bound + 1)
    flags[:2] = b"\x00\x00"
    for q in range(2, isqrt(bound) + 1):
        if flags[q]:
            flags[q*q::q] = b"\x00" * ((bound - q*q) // q + 1)
    return flags


def covered_by_length(p, e):
    if e < p - 1:
        return True
    a, b = divmod(e, p)
    endpoints = sorted({1, p, b + 1, p - b})
    for lo, hi in zip(endpoints, endpoints[1:]):
        r, s = a + (lo <= b), a + (lo >= p - b)
        threshold = (r + s)**2 - (r * (r - 1) + s * (s - 1)) // 2
        assert r + s > 0
        if hi - lo >= threshold:
            return True
    return False


def larger_example(p, e, xi, expected_d2, expected_characters):
    ell = e * p + 1
    assert trial_prime(p) and trial_prime(ell)
    assert e > SLOPE * p
    a = min(e % p, -e % p)
    assert 108 * (e + a) < p * p
    assert xi != 1 and pow(xi, p, ell) == 1
    roots = sorted(int(t) for t, _ in surviving_polynomial(p, ell).roots())
    assert roots == ([] if e % p else [1, ell - 1])

    # Invert (exp(X)-1)/X modulo X^(p-2). Factorials are units.
    inverse_factorials = []
    factorial = 1
    for k in range(1, p - 1):
        factorial = factorial * k % p
        inverse_factorials.append(pow(factorial, -1, p))
    series = fmpz_mod_poly_ctx(p)(inverse_factorials).inverse_series_trunc(p - 2)
    irregular = [k for k in range(2, p - 2, 2) if not series[k]]
    assert irregular == sorted(expected_characters)

    logs = {pow(xi, j, ell): j for j in range(p)}
    values = dict.fromkeys([2] + irregular, 0)
    inverse_two = pow(2, -1, p)
    scale = pow(1 - xi, -1, ell)
    for j in range(1, (p + 1) // 2):
        unit = pow(xi, (1 - j) * inverse_two % p, ell) * (1 - pow(xi, j, ell)) * scale % ell
        symbol = logs[pow(unit, e, ell)]
        for k in values:
            values[k] = (values[k] + pow(j, -k, p) * symbol) % p
    assert values.pop(2) == expected_d2 and values == expected_characters
    return {"p": p, "e": e, "ell": ell, "root": xi, "ratios": roots,
            "covered_by_length": covered_by_length(p, e),
            "character_2": expected_d2, "irregular_characters": values}


def main():
    cutoff = 9 * SLOPE**2 + 3 * SLOPE - 1
    prime = prime_flags(SLOPE * (cutoff - 1)**2 + 1)
    total = Counter()
    finite = Counter()
    resonant = Counter()
    exceptional = []
    for p in range(7, cutoff):
        if not prime[p]:
            continue
        for e in range(2, SLOPE * p + 1, 2):
            ell = e * p + 1
            if not prime[ell]:
                continue
            a, b = divmod(e, p)
            total[a] += 1
            if covered_by_length(p, e):
                continue
            finite[a] += 1
            ratios = sorted(int(t) for t, _ in surviving_polynomial(p, ell).roots())
            inverse_powers = {pow(t, -p, ell) for t in ratios}
            assert inverse_powers.isdisjoint({(-1 - u) % ell for u in inverse_powers})
            expected = [] if b else [1, ell - 1]
            if not b:
                resonant[a] += 1
            if ratios != expected:
                xi = next(value for g in range(2, ell) if (value := pow(g, e, ell)) != 1)
                assert ratios == split_ratios(p, ell, xi)
                exceptional.append({"p": p, "ell": ell, "e": e, "ratios": ratios,
                                    "inverse_powers": sorted(inverse_powers)})
    assert sum(finite.values()) == 5194
    assert exceptional == [{"p": 7, "ell": 379, "e": 54, "ratios": [121, 341, 347],
                            "inverse_powers": [61, 193, 294]}]
    examples = [larger_example(2003, 36576, 67393997, 943, {60: 506, 600: 665}),
                larger_example(4001, 64016, 215564592, 3485, {534: 3509})]
    assert not examples[0]["covered_by_length"]

    sources = ("SECOND_CASE_SHIFT_DETERMINANT_BOUND.md", Path(__file__).name,
               "second_case_split_two_wrap_checks.py", "second_case_cusp_two_ratio_checks.py")
    result = {"slope": SLOPE, "uniform_cutoff": cutoff,
              "total_below_cutoff_by_quotient": dict(sorted(total.items())),
              "finite_checks_by_quotient": dict(sorted(finite.items())),
              "finite_checks_p_divides_e_by_quotient": dict(sorted(resonant.items())),
              "finite_check_count": sum(finite.values()), "extra_ratio_sets": exceptional,
              "larger_support_examples": examples,
              "sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                         for name in sources}}
    output = ROOT / "second_case_shift_determinant_checks.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Verified {sum(finite.values())} finite prime pairs, "
          f"{len(exceptional)} exceptional ratio set, and {len(examples)} larger support examples")


if __name__ == "__main__":
    main()
