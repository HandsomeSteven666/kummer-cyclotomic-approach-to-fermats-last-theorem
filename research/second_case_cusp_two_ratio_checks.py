"""Verify the auxiliary support examples and the prime-field symmetry test."""

import hashlib
import json
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx

from second_case_spectral_auxiliary_checks import irregular_indices, prime
from second_case_split_two_wrap_checks import surviving_polynomial


ROOT = Path(__file__).resolve().parent


def inverse_power_set(ratios, p, ell):
    values = {pow(t, -p, ell) for t in ratios}
    assert values.isdisjoint({(-1 - u) % ell for u in values})
    return sorted(values)


def split_ratios(p, ell, xi):
    e = (ell - 1) // p
    assert pow(xi, p, ell) == 1 and xi != 1
    powers = [(pow(xi, j, ell), pow(xi, -j, ell)) for j in range(1, (p + 1) // 2)]
    direct = [t for t in range(1, ell) if all(
        pow(1 + t * x, e, ell) == pow(1 + t * y, e, ell) for x, y in powers
    )]
    roots = sorted(int(t) for t, _ in surviving_polynomial(p, ell).roots())
    assert direct == roots
    return roots


def split_support(p, ell, xi, expected_d2, expected_irregular, expected_overlap):
    assert prime(p) and prime(ell) and (ell - 1) == 4 * p * p
    e = (ell - 1) // p
    ratios = split_ratios(p, ell, xi)
    assert ratios == [1, ell - 1]
    logs = {pow(xi, j, ell): j for j in range(p)}
    half = range(1, (p + 1) // 2)
    inverse_two = pow(2, -1, p)
    eta = {}
    cusp = {}
    for j in range(1, p):
        x = pow(xi, j, ell)
        unit = pow(xi, (1 - j) * inverse_two % p, ell)
        unit = unit * (1 - x) * pow(1 - xi, -1, ell) % ell
        eta[j] = logs[pow(unit, e, ell)]
        denom_inverse = pow(p * (1 - x), -1, ell)
        cusp[j] = logs[pow(denom_inverse, e, ell)]
        assert cusp[j] == logs[pow(x * denom_inverse, e, ell)]
        assert cusp[j] == (-logs[pow(p * (1 - xi), e, ell)] - eta[j]) % p
    assert all(cusp[j] == cusp[p - j] for j in half)
    values = {}
    for a in range(2, p - 1, 2):
        values[a] = sum(pow(j, -a, p) * eta[j] for j in half) % p
        assert sum(pow(j, -a, p) * cusp[j] for j in half) % p == -values[a] % p
    detected = {a: values[a] for a in irregular_indices(p)}
    overlap = sum(pow(u, e, ell) == pow(1 - u, e, ell) == 1 for u in range(2, ell))
    assert values[2] == expected_d2 and detected == expected_irregular
    assert overlap == expected_overlap
    return {"p": p, "ell": ell, "e": e, "root": xi, "ratios": ratios,
            "inverse_powers": inverse_power_set(ratios, p, ell),
            "character_2": values[2], "irregular_characters": detected,
            "nonconsecutive_intersection_size": overlap}


def nonsplit_ratios(p, ell, modulus):
    assert prime(p) and prime(ell)
    f = len(modulus) - 1
    assert pow(ell, f, p) == 1 and all(pow(ell, j, p) != 1 for j in range(1, f))
    e = (ell**f - 1) // p
    ctx = fmpz_mod_poly_ctx(ell)
    field = fq_default_ctx(modulus=ctx(modulus), var="w")
    xi = field.gen()**e
    assert xi != 1 and xi**p == 1
    powers = [(xi**j, xi**(p - j)) for j in range(1, (p + 1) // 2)]
    direct = [t for t in range(1, ell) if all(
        (1 + t * x)**e == (1 + t * y)**e for x, y in powers
    )]

    factors = []
    shift = 1
    remaining = e
    while remaining:
        remaining, digit = divmod(remaining, ell)
        if digit:
            factors.append((shift, digit))
        shift = shift * ell % p
    cyclotomic_group = ctx([-1] + [0] * (p - 1) + [1])
    ratios = []
    for t in range(1, ell):
        value = ctx(1)
        for shift, digit in factors:
            factor = ctx([1] + [0] * (shift - 1) + [t])
            value = (value * pow(factor, digit, cyclotomic_group)) % cyclotomic_group
        coefficients = list(value.coeffs())
        coefficients.extend([0] * (p - len(coefficients)))
        if all(coefficients[j] == coefficients[p - j] for j in range(1, (p + 1) // 2)):
            ratios.append(t)
    assert ratios == direct
    return {"p": p, "ell": ell, "residue_degree": f, "modulus": modulus,
            "root": [int(coefficient) for coefficient in xi.to_list()], "ratios": ratios}


def main():
    split = [split_support(*example) for example in (
        (37, 5477, 4191, 17, {32: 36}, 0),
        (67, 17957, 14921, 58, {58: 39}, 0),
        (103, 42437, 38960, 9, {24: 27}, 12),
        (157, 98597, 22507, 1, {62: 52, 110: 11}, 12),
    )]
    p, ell = 7, 379
    assert prime(p) and prime(ell) and (ell - 1) % p == 0
    xi = pow(2, (ell - 1) // p, ell)
    ratios = split_ratios(p, ell, xi)
    assert ratios == [121, 341, 347]
    pair_only = {"p": p, "ell": ell, "root": xi, "ratios": ratios,
                 "inverse_powers": inverse_power_set(ratios, p, ell)}
    nonsplit = [nonsplit_ratios(67, 29, [27, 2, 0, 1]),
                nonsplit_ratios(631, 47, [3, 1] + [0] * 43 + [1])]
    sources = ("SECOND_CASE_CUSP_AND_TWO_RATIO_SEEDS.md", Path(__file__).name,
               "second_case_split_two_wrap_checks.py", "second_case_spectral_auxiliary_checks.py")
    result = {"split_support": split, "pair_only": pair_only, "nonsplit": nonsplit,
              "sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                         for name in sources}}
    output = ROOT / "second_case_cusp_two_ratio_checks.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Verified {len(split)} split support rows, one two-ratio example, and {len(nonsplit)} nonsplit examples")


if __name__ == "__main__":
    main()
