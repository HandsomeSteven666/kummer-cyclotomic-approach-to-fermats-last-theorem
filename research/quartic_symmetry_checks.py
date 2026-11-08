"""Exact quartic orbit-symmetry calculations; no complete FLT claim."""
from math import comb, factorial, isqrt
from fractions import Fraction
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent


def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def mul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] = (c[i + j] + x * y) % p
    return trim(c)


def power(a, n, p):
    result = [1]
    while n:
        if n & 1:
            result = mul(result, a, p)
        a = mul(a, a, p)
        n >>= 1
    return result


def add(a, b, scale, p):
    out = a[:] + [0] * max(0, len(b) - len(a))
    for i, x in enumerate(b):
        out[i] = (out[i] + scale * x) % p
    return trim(out)


def complement(a, p):
    result = [0] * len(a)
    for j, c in enumerate(a):
        for i in range(j + 1):
            result[i] = (result[i] + c * comb(j, i) * (-1) ** i) % p
    return trim(result)


def reciprocal(a, formal_degree, p):
    return trim([((-1) ** formal_degree) *
                 (a[formal_degree - i] if 0 <= formal_degree - i < len(a) else 0) % p
                 for i in range(formal_degree + 1)])


def divide(a, b, p):
    a = a[:]
    out = [0] * max(1, len(a) - len(b) + 1)
    inv = pow(b[-1], -1, p)
    while a != [0] and len(a) >= len(b):
        k = len(a) - len(b)
        c = a[-1] * inv % p
        out[k] = c
        for j, x in enumerate(b):
            a[k + j] = (a[k + j] - c * x) % p
        trim(a)
    assert a == [0]
    return trim(out)


def evaluate(a, t, p):
    out = 0
    for x in reversed(a):
        out = (out * t + x) % p
    return out


def orbit(v, p):
    i, j = pow(v, -1, p), pow(1 - v, -1, p)
    return {v, (1 - v) % p, i, j, (1 - i) % p, (1 - j) % p}


def binomial_even_coefficients(p):
    product = [Fraction(1)]
    for a in range(p):
        out = [Fraction(0)] * (len(product) + 1)
        for j, x in enumerate(product):
            out[j] -= a * x
            out[j + 1] += x
        product = out
    e = [x / factorial(p) for x in product]
    e[1] -= Fraction(1, p)
    e[p] += Fraction(1, p)
    assert all(x.denominator % p for x in e)
    reduced = [x.numerator * pow(x.denominator, -1, p) % p for x in e]
    even_part = [(x * (1 + (-1) ** j)) % p for j, x in enumerate(reduced)]
    expected = [0] * (p + 1)
    expected[p - 1] = p - 1
    assert even_part == expected
    assert reduced[4] == 0


def case(p):
    assert p >= 7 and all(p % a for a in range(2, isqrt(p) + 1))
    binomial_even_coefficients(p)
    A = [0] + [pow(a, -1, p) for a in range(1, p)]
    D = [0] + [pow(a, -4, p) for a in range(1, p)]
    Dc = complement(D, p)
    a4 = [(x * pow(24, -1, p)) % p for x in power(A, 4, p)]
    trace = [0] * (4 * p + 1)
    for j, x in enumerate(D):
        trace[p + j] = (trace[p + j] + x) % p
        trace[2 * p + j] = (trace[2 * p + j] + x) % p
    for j, x in enumerate(Dc):
        trace[j] = (trace[j] + 2 * x) % p
        trace[p + j] = (trace[p + j] - 3 * x) % p
        trace[2 * p + j] = (trace[2 * p + j] + x) % p
        trace[2 * p - j] = (trace[2 * p - j] + x) % p
        trace[3 * p - j] = (trace[3 * p - j] - 3 * x) % p
        trace[4 * p - j] = (trace[4 * p - j] + 2 * x) % p
    trace = trim(trace)
    assert complement(trace, p) == trace
    assert reciprocal(trace, 4 * p, p) == trace
    residual = add(a4, trace, pow(2, -1, p), p)
    assert all(x == 0 for x in residual[:p + 1])
    assert complement(residual, p) == residual
    assert reciprocal(residual, 4 * p, p) == residual
    f2, g3 = [1, p - 1, 1], [0, 1, p - 1]
    divisor = power(g3, p + 1, p)
    H = divide(residual, divisor, p)
    n = p - 3
    assert len(H) - 1 <= n
    assert complement(H, p) == H
    assert reciprocal(H, n, p) == H
    work = H[:]
    coordinates = []
    basis_orders = []
    for j in range(n // 6 + 1):
        coefficient = work[2 * j] if 2 * j < len(work) else 0
        basis = mul(power(f2, n // 2 - 3 * j, p), power(g3, 2 * j, p), p)
        coordinates.append(coefficient)
        assert next(k for k, value in enumerate(basis) if value) == 2 * j
        assert complement(basis, p) == basis
        assert reciprocal(basis, n, p) == basis
        basis_orders.append(2 * j)
        work = add(work, basis, -coefficient, p)
    assert work == [0]
    ambiguity = mul(divisor, power(f2, n // 2, p), p)
    assert ambiguity != [0] and all(x == 0 for x in ambiguity[:p + 1])
    assert complement(ambiguity, p) == ambiguity
    assert reciprocal(ambiguity, 4 * p, p) == ambiguity
    q4 = [1, 4, 1]
    roots = [v for v in range(2, p) if evaluate(q4, v, p) == 0]
    exceptional = sorted(orbit(roots[0], p)) if roots else []
    if roots:
        assert len(roots) == 2 and roots[0] * roots[1] % p == 1
        assert all(v in exceptional for v in roots)
        assert len(exceptional) == (3 if p == 13 else 6)
        assert all(v * (v + 1) % p != 0 for v in roots)
    for v in range(2, p):
        direct_high = sum(a ** 3 * pow(v, a, p) for a in range(1, p)) % p
        predicted_high = -v * evaluate(q4, v, p) * pow((v - 1) ** 3, -1, p) % p
        assert direct_high == predicted_high
        # The exact residual identity, evaluated at a field point.
        q = v
        z = (1 - pow(v, -1, p)) % p
        rhs_trace = (q * (1 + q) * evaluate(D, v, p)
                     + (1 - q) * (2 - q) * evaluate(D, 1 - v, p)
                     + q * q * (q - 1) * (2 * q - 1) * evaluate(D, z, p)) % p
        assert rhs_trace == evaluate(trace, v, p)
        assert (pow(evaluate(A, v, p), 4, p) * pow(24, -1, p)
                + rhs_trace * pow(2, -1, p)) % p == (
                    pow(v * (1 - v), p + 1, p) * evaluate(H, v, p)) % p
    failure = None
    if p == 11:
        left = evaluate(a4, 2, p)
        right = -evaluate(trace, 2, p) * pow(2, -1, p) % p
        assert (left, right, (left - right) % p) == (6, 3, 3)
        failure = {"v": 2, "A4_div_24": left, "minus_trace_div_2": right,
                   "difference": 3, "scope": "failure of a proposed universal identity, not a Fermat parameter"}
    return {"p": p, "invariant_remainder_formal_degree": n,
            "ambiguity_space_dimension": n // 6 + 1, "H_coordinates_in_f2_g3_basis": coordinates,
            "invariant_basis_orders_at_zero": basis_orders,
            "H_coefficients": H, "H_zero_polynomial": H == [0],
            "quadratic_exception_roots": roots, "unique_exceptional_orbit": exceptional,
            "nonzero_ambiguity_low_jet_vanishes": True,
            "universal_identity_failure_witness": failure}


def main():
    cases = [case(p) for p in (7, 11, 13, 17, 19, 23, 37, 47, 59)]
    report = {"scope": "Exact symmetry identities and nonzero ambiguity witnesses, not a complete Fermat proof",
              "cases": cases,
              "sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in
                         ("QUARTIC_RECONSTRUCTION_OBSTRUCTION.md", "quartic_symmetry_checks.py",
                          "TRILOG_DEPENDENCY_AUDIT.md", "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md")}}
    (ROOT / "quartic_symmetry_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps([{k: v for k, v in c.items() if k != "H_coefficients"} for c in cases], ensure_ascii=False))


if __name__ == "__main__":
    main()
