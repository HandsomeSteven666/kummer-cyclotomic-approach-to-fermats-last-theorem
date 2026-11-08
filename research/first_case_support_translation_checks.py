"""Verify the local support translation and generalized Bernoulli residues."""

import hashlib
import json
from math import comb
from pathlib import Path

from sympy import isprime, primitive_root


ROOT = Path(__file__).resolve().parent


def lift_root(p, ell, xi):
    modulus = ell ** (p + 1)
    root = xi
    for _ in range(p.bit_length() + 1):
        derivative = p * pow(root, p - 1, modulus)
        root = (root - (pow(root, p, modulus) - 1) * pow(derivative, -1, modulus)) % modulus
    assert root % ell == xi and pow(root, p, modulus) == 1
    return root


def evaluate(coefficients, x, p):
    value = 0
    for coefficient in reversed(coefficients):
        value = (x * value + coefficient) % p
    return value


def local_profile(p, ell):
    assert isprime(p) and isprime(ell) and (ell - 1) % (p * p) == 0
    e = (ell - 1) // p
    g = next(g for g in range(2, ell) if pow(g, e, ell) != 1)
    xi = pow(g, e, ell)
    logs = {pow(xi, j, ell): j for j in range(p)}
    assert len(logs) == p

    def symbol(a):
        return logs[pow(a, e, ell)]

    inverse_two = pow(2, -1, p)
    scale = pow(1 - xi, -1, ell)
    d = [0] + [symbol(pow(xi, (1-a)*inverse_two % p, ell) * (1-pow(xi, a, ell)) * scale)
               for a in range(1, p)]
    d[0] = -sum(d) % p
    assert d[1] == 0 and all(d[a] == d[-a] for a in range(1, p))

    # The chosen leading unit makes the product a local p-th power class.
    modulus = ell ** (p + 1)
    root = lift_root(p, ell, xi)
    leading_unit = (1-xi) * pow(g, d[0], ell) % ell
    x = (-root + ell**p * leading_unit) % modulus
    b = []
    for j in range(p):
        numerator = (x + pow(root, j, modulus)) % modulus
        if j == 1:
            numerator, remainder = divmod(numerator, ell**p)
            assert remainder == 0 and numerator % ell != 0
        b.append(symbol(numerator * pow(x+1, -1, ell)))
    assert sum(b) % p == 0 and b == [d[j-1] for j in range(p)]

    d_coefficients = [d[0]] + [-sum(pow(a, -k, p) * d[a] for a in range(1, p)) % p
                               for k in range(1, p-1)] + [-sum(d) % p]
    b_coefficients = [b[0]] + [-sum(pow(j, -k, p) * b[j] for j in range(1, p)) % p
                               for k in range(1, p-1)] + [-sum(b) % p]
    assert [evaluate(d_coefficients, a, p) for a in range(p)] == d
    assert [evaluate(b_coefficients, a, p) for a in range(p)] == b
    assert d_coefficients[-1] == 0 and not any(d_coefficients[1::2])
    translated = [sum((-1)**(k-i) * comb(k, i) * d_coefficients[k] for k in range(i, p)) % p
                  for i in range(p)]
    assert translated == b_coefficients
    degree = max(i for i, value in enumerate(d_coefficients) if value)
    assert degree == p-3 and b_coefficients[degree-1] == -degree*d_coefficients[degree] % p
    highest_symbol = sum(pow(a, -degree, p) * d[a] for a in range(1, (p+1)//2)) % p
    assert d_coefficients[degree] == -2*highest_symbol % p
    return {"p": p, "ell": ell, "root": xi, "degree": degree, "symbol_at_zero": d[0],
            "highest_even_character_value": highest_symbol}


def bernoulli_sum(p, m, g, paired=False):
    modulus = p**3
    step = pow(g, -m*p*p, modulus)
    a, omega, total = 1, 1, 0
    for _ in range(p-1):
        if not paired:
            total = (total + a*omega) % modulus
        elif 2*a < p:
            total = (total + (2*a-p)*omega) % modulus
        a = a*g % p
        omega = omega*step % modulus
    assert a == omega == 1 and total % p == 0
    return total


def bernoulli_check(p, m, expected):
    assert isprime(p) and m % 2 == 1 and 3 <= m <= p-2
    g = int(primitive_root(p))
    total = bernoulli_sum(p, m, g)
    assert total == bernoulli_sum(p, m, pow(g, -1, p), paired=True)
    lifted_index = (p - 1 - m) * p + 1
    if p < 20000:
        assert total == sum(pow(a, 1-m*p*p, p**3) for a in range(1, p)) % p**3
        if m <= p - 4:
            assert total == sum(pow(a, lifted_index, p**3) for a in range(1, p)) % p**3
    assert total // p == expected and expected % p == 0 and expected // p != 0
    return {"p": p, "m": m, "primitive_root": g, "bernoulli_mod_p_squared": expected,
            "quotient_mod_p": expected // p, "ordinary_bernoulli_index": lifted_index}


def main():
    local = [local_profile(p, ell) for p, ell in ((7, 197), (37, 5477), (67, 17957),
                                                (103, 42437), (157, 98597))]
    residues = [bernoulli_check(*args) for args in ((37, 5, 851), (67, 9, 2278), (103, 79, 103),
                                                  (16843, 3, 243078176), (2124679, 3, 828227495027))]
    sources = ("FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md", Path(__file__).name,
               "FIRST_CASE_FOURTH_TEICH_LIFT.md", "FIRST_CASE_PAIRED_SPECTRUM.md")
    result = {"local_models": local, "generalized_bernoulli": residues,
              "sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT / "first_case_support_translation_checks.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"Verified {len(local)} local models and {len(residues)} generalized Bernoulli residues")


if __name__ == "__main__":
    main()
