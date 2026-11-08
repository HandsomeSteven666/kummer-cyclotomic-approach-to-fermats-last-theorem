"""Exact finite certificates for the enlarged auxiliary-prime examples."""

import hashlib
import json
from math import comb, isqrt
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx


ROOT = Path(__file__).resolve().parent


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def irregular_indices(p):
    bernoulli = [1]
    for k in range(1, p - 2):
        numerator = -sum(comb(k + 1, j) * b for j, b in enumerate(bernoulli))
        bernoulli.append(numerator * pow(k + 1, -1, p) % p)
    return [k for k in range(2, p - 2, 2) if bernoulli[k] == 0]


def check(p, ell, f, modulus, root, expected_indices, expected_d):
    assert prime(p) and prime(ell)
    assert pow(ell, f, p) == 1 and all(pow(ell, j, p) != 1 for j in range(1, f))
    e = (ell**f - 1) // p
    assert e % p != 0
    if f == 1:
        field = fq_default_ctx(ell, 1)
    else:
        field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)(modulus), var="w")
    if root is None:
        xi = field.gen()**e
    else:
        xi = sum((field(coef) * field.gen()**j for j, coef in enumerate(root)), field(0))
    roots = [xi**j for j in range(p)]
    assert xi**p == 1 and len({str(x) for x in roots}) == p
    root_logs = {str(x): j for j, x in enumerate(roots)}

    def symbol(value):
        return root_logs[str(value**e)]

    half = (p - 1) // 2
    inverse_two = pow(2, -1, p)
    units = [
        xi**(((1 - j) * inverse_two) % p) * (1 - roots[j]) / (1 - xi)
        for j in range(1, half + 1)
    ]
    indices = irregular_indices(p)
    assert indices == expected_indices
    values = {
        k: sum(pow(j, -k, p) * symbol(unit)
               for j, unit in enumerate(units, 1)) % p
        for k in indices
    }
    assert values == expected_d and any(values.values())
    fer = []
    symmetric = []
    retained = []
    rejected_mode = {}
    for u in range(1, ell):
        total = (pow(u, p, ell) + 1) % ell
        if total == 0 or symbol(field(total)) != 0:
            continue
        fer.append(u)
        row = [
            symbol((field(u) + xi_j) /
                   ((1 - xi_j) * field(p * (u + 1))))
            for xi_j in roots[1:]
        ]
        assert sum(row) % p == 0
        if row != row[::-1]:
            continue
        symmetric.append(u)
        coefficients = [
            pow(half, -1, p) * sum(pow(j, -k, p) * row[j - 1]
                                   for j in range(1, half + 1)) % p
            for k in range(0, p - 1, 2)
        ]
        for j in range(1, half + 1):
            assert sum(c * pow(j, 2*i, p) for i, c in enumerate(coefficients)) % p == row[j-1]
        forbidden = [(2*i, c) for i, c in enumerate(coefficients)
                     if c and 2*i not in values]
        if forbidden:
            rejected_mode[u] = forbidden[0]
        else:
            retained.append(u)
    assert symmetric == ([] if ell == 2 else [1]) and retained == []
    if f == 1:
        nc_count = sum(pow(a, e, ell) == pow((1-a) % ell, e, ell) == 1
                       for a in range(2, ell))
        assert nc_count == 15
    elif ell != 2:
        assert symbol(field(pow(2, -1, ell))) == 0
        nc_count = None
    else:
        w = field.gen()**((ell**f - 1)//7)
        assert w != 1 and w**7 == 1 and symbol(w) == symbol(1-w) == 0
        nc_count = None
    return {
        "p": p, "ell": ell, "f": f, "e": e, "root": str(xi), "modulus": modulus,
        "irregular_indices": indices, "character_values": values,
        "fermat_residue_count": len(fer), "symmetric_residues": symmetric,
        "survivors": retained, "first_forbidden_mode_and_coefficient": rejected_mode,
        "nonconsecutive_intersection_count_if_split": nc_count,
    }


def main():
    binary_modulus = [int(j in {0, 6, 11, 12, 14, 15, 17, 20, 45}) for j in range(46)]
    cases = [
        check(37, 11471, 1, None, [1305], [32], {32: 14}),
        check(67, 29, 3, [27, 2, 0, 1], [27, 26, 11], [58], {58: 42}),
        check(631, 2, 45, binary_modulus, None, [80, 226], {80: 0, 226: 137}),
    ]
    sources = ("SECOND_CASE_SPECTRAL_AUXILIARY_SEED.md", Path(__file__).name)
    report = {
        "cases": cases,
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                         for name in sources},
    }
    (ROOT / "second_case_spectral_auxiliary_checks.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(json.dumps(cases))


if __name__ == "__main__":
    main()
