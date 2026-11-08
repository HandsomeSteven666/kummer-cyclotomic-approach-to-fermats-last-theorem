"""Exact finite cross-checks; no hypothetical Fermat solution is manufactured."""
from pathlib import Path
import hashlib
import json
from math import isqrt

ROOT = Path(__file__).resolve().parent


def primes(n):
    return [p for p in range(5, n + 1)
            if all(p % q for q in range(2, isqrt(p) + 1))]


def mul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] = (c[i + j] + x * y) % p
    return c


def rank(matrix, p):
    a = [row[:] for row in matrix]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][j] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][j], -1, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(len(a)):
            if i != r:
                c = a[i][j]
                a[i] = [(x - c * y) % p for x, y in zip(a[i], a[r])]
        r += 1
    return r


def check_columns(p, t, indices):
    factors = {}
    for i in indices:
        a, b = [0] * (i + 1), [0] * (i + 1)
        a[0], a[i] = t, (1 - t) % p
        b[0], b[i] = (1 - t) % p, t
        factors[i] = mul(a, b, p)
    total = [1]
    for factor in factors.values():
        total = mul(total, factor, p)
    degree = 2 * sum(indices)
    columns = []
    for i in indices:
        other = [1]
        for j in indices:
            if j != i:
                other = mul(other, factors[j], p)
        col = [(-i * x) % p for x in total]
        for k, x in enumerate(other):
            col[k + i] = (col[k + i] + i * x) % p
        columns.append(col)
    matrix = [[col[k] for col in columns] for k in range(degree + 1)]
    assert degree < p
    assert rank(matrix, p) == len(indices)
    # Independent rational derivative check after clearing A_i B_i.
    for i in indices:
        a = [t] + [0] * (i - 1) + [(1 - t) % p]
        b = [(1 - t) % p] + [0] * (i - 1) + [t]
        da = [(k * a[k]) % p for k in range(1, len(a))]
        db = [(k * b[k]) % p for k in range(1, len(b))]
        lhs, rhs = mul(da, b, p), mul(a, db, p)
        difference = [(x - y) % p for x, y in zip(lhs, rhs)]
        expected = [0] * (2 * i)
        expected[i - 1] = ((1 - 2 * t) * i) % p
        assert difference == expected


def check_fourier(p, v):
    h = (p - 1) // 2
    values = [0] * h
    # Direct definition, with the exponent index advanced by multiplication.
    for a in range(1, p):
        term = pow(v, a, p)
        step = pow(a, -2, p)
        for k in range(h):
            values[k] = (values[k] + term) % p
            term = term * step % p
    assert values[0] == 0
    inv_h = pow(h, -1, p)
    for j in range(1, h + 1):
        weight, s = 1, 0
        for value in values:
            s = (s + value * weight) % p
            weight = weight * j * j % p
        assert s * inv_h % p == (pow(v, j, p) + pow(v, p - j, p)) % p
    assert (all(x == 0 for x in values[1:])) == (v == p - 1)
    assert values[-1] == v * (v + 1) * pow((v - 1) ** 2, -1, p) % p
    return {"p": p, "v": v, "all_even_zero": v == p - 1,
            "L2": values[1], "highest_even": values[-1]}


def spectrum(p):
    assert all(p % q for q in range(2, isqrt(p) + 1))
    divisors = [q for q in range(2, p) if (p - 1) % q == 0
                and all(q % d for d in range(2, isqrt(q) + 1))]
    g = next(g for g in range(2, p)
             if all(pow(g, (p - 1) // q, p) != 1 for q in divisors))
    # theta_2 in powers of sigma_g; sigma_a^{-1}=sigma_g^j.
    coefficients = [int(pow(g, -j, p) >= (p + 1) // 2) for j in range(p - 1)]
    values = []
    for m in range(1, p - 1, 2):
        direct = sum(pow(a, -m, p) for a in range((p + 1) // 2, p)) % p
        z = pow(g, m, p)
        horner = 0
        for c in reversed(coefficients):
            horner = (horner * z + c) % p
        assert direct == horner
        values.append([m, direct])
    zero = [m for m, value in values if value == 0]
    n = 0
    while (n + 1) * (n + 2) <= p - 1:
        n += 1
    assert len(zero) < n
    return {"p": p, "primitive_root": g, "all_odd_eigenvalues": values,
            "zero_odd_characters": zero, "orbit_rank_lower_bound": n,
            "conditional_on_Stickelberger_first_case_excluded": True}


def main():
    column_checks = 0
    bounds = []
    for p in primes(47):
        n = 0
        while (n + 1) * (n + 2) <= p - 1:
            n += 1
        bounds.append({"p": p, "independent_orbit_classes": n,
                       "degree": n * (n + 1)})
        sets = [list(range(1, n + 1))]
        # Nonconsecutive support also exercises the general subset statement.
        odd = list(range(1, n + 1, 2))
        if odd != sets[0]:
            sets.append(odd)
        for t in range(2, p):
            if 2 * t % p == 1:
                continue
            for indices in sets:
                check_columns(p, t, indices)
                column_checks += 1
    fourier_checks = 0
    for p in primes(47):
        for v in range(2, p):
            check_fourier(p, v)
            fourier_checks += 1
    selected = [check_fourier(1093, v) for v in (2, 547, 1092)]
    report = {
        "scope": "Finite arithmetic identities only; not a proof of FLT or of any class-group hypothesis",
        "orbit_column_checks": column_checks,
        "fourier_parameter_checks": fourier_checks,
        "bounds": bounds,
        "selected_1093": selected,
        "annihilator_spectra": [spectrum(p) for p in (37, 157)],
        "sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                   for name in ("FIRST_CASE_ORBIT_RANK.md", "FINITE_POLYLOG_FOURIER.md",
                                "first_case_rank_fourier_checks.py")},
    }
    target = ROOT / "first_case_rank_fourier_checks.json"
    target.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    compact = {k: v for k, v in report.items() if k not in ("sha256", "annihilator_spectra")}
    compact["annihilator_spectra"] = [{k: v for k, v in case.items() if k != "all_odd_eigenvalues"}
                                       for case in report["annihilator_spectra"]]
    print(json.dumps(compact, ensure_ascii=False))


if __name__ == "__main__":
    main()
