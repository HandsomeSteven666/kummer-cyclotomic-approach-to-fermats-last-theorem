"""Verify two large split primes in the sparse dilation descent criterion."""

import json
from itertools import product
from pathlib import Path

from flint import fmpz_mod_poly_ctx
from sympy import cyclotomic_poly, discrete_log, isprime, primitive_root

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_reduced_wendt_seed import retention


ROOT = Path(__file__).resolve().parent
CASES = (
    (484417, 171374, 656624336999, 421077112562,
     ((1, 1), (3, 1), (6, -1), (7, -1), (10, 1), (13, 1)),
     (15380031076, 641244305924), 177498),
    (499327, 15760, 2377514552227, 2102581551938,
     ((1, 1), (2, 1), (6, -1), (13, 1)),
     (1270735334037, 1106779218191), 23686),
)


def circular_symbols(p, ell, xi, exponents):
    e = (ell-1)//p
    half = pow(2, -1, p)
    xi_half = pow(xi, half, ell)
    xi_minus_half = pow(xi_half, -1, ell)
    raw = [1]*len(exponents)
    sine = [1]*len(exponents)
    sums = [0]*len(exponents)
    index_sums = [0]*len(exponents)
    x, y, z = xi, xi_half, xi_minus_half
    for i in range(1, (p+1)//2):
        for j, exponent in enumerate(exponents):
            w = pow(i, exponent, p)
            raw[j] = raw[j]*pow(1-x, w, ell) % ell
            sine[j] = sine[j]*pow(y-z, w, ell) % ell
            sums[j] = (sums[j]+w) % p
            index_sums[j] = (index_sums[j]+i*w) % p
        x, y, z = x*xi % ell, y*xi_half % ell, z*xi_minus_half % ell
    result = []
    for value, comparison, total, index_total in zip(raw, sine, sums, index_sums, strict=True):
        assert total == 0
        symbol = pow(value, e, ell)*pow(xi, -e*index_total*half % p, ell) % ell
        assert symbol == pow(comparison, e, ell)
        assert pow(symbol, p, ell) == 1
        digit = int(discrete_log(ell, symbol, xi, order=p)) if symbol != 1 else 0
        assert 0 <= digit < p and pow(xi, digit, ell) == symbol
        result.append((symbol, digit))
    return result


def relative_sum(p, k):
    modulus = p**3
    direct = sum(a*pow(pow(a, p*p, modulus), k-p, modulus) for a in range(1, p)) % modulus
    g = int(primitive_root(p))
    step = pow(g, p*p*(k-p), modulus)
    a = v = 1
    recurrence = 0
    for _ in range(p-1):
        recurrence = (recurrence+a*v) % modulus
        a, v = a*g % p, v*step % modulus
    assert a == v == 1 and recurrence == direct
    assert direct and direct % (p*p) == 0
    return direct


def check_distinct_residue_witnesses():
    p, ell, xi = 7, 29, 16
    ring = fmpz_mod_poly_ctx(ell)
    X = ring([0, 1])
    assert xi != 1 and pow(xi, p, ell) == 1
    powers = {b: X**b for b in range(1, 4)}
    primitive = {
        b: ring([int(c) for c in reversed(cyclotomic_poly(p*b, polys=True).all_coeffs())]) for b in powers
    }
    checked = 0
    for exponents in product(range(p), repeat=len(powers)):
        active = {b: pow(xi, i, ell) for b, i in zip(powers, exponents, strict=True) if i}
        if not active:
            continue
        largest = max(active)
        t = active[largest]
        witness = primitive[largest].gcd(t-powers[largest])
        assert witness.degree() > 0
        assert witness.gcd(1-t*powers[largest]).degree() == 0
        assert witness.gcd((t-powers[largest]).derivative()).degree() == 0
        for b, t in active.items():
            if b != largest:
                assert witness.gcd((t-powers[b])*(1-t*powers[b])).degree() == 0
        checked += 1
    return checked


def main():
    witness_checks = check_distinct_residue_witnesses()
    cases = []
    for p, k, ell, xi, terms, pair, expected_digit in CASES:
        assert p < 2**64 and ell < 2**64 and isprime(p) and isprime(ell)
        assert (ell-1) % p == 0 and 1 < xi < ell and pow(xi, p, ell) == 1
        e = (ell-1)//p
        assert e % p
        assert bernoulli_indices(p) == [k]
        s = len(terms)
        assert s == len(set(b for b, _ in terms)) and all(1 <= b < p and c in (-1, 1) for b, c in terms)
        values = [c*pow(b, p-k, p) % p for b, c in terms]
        assert sum(values) % p == 0
        B = sum(b for b, _ in terms)
        A = sum(b*c for b, c in terms)
        delta = (e*A+p//2) % p-p//2
        D = e*B+abs(delta)
        assert p > 2*s and 108*p*B*D < (p-2*s)**3 and 12*p*D < ell*(p-2*s)
        assert 108*p*e*B*B < (p-2*s)**3 and 12*p*e*B < ell*(p-2*s)
        a, b = pair
        assert 0 < a < ell-1 and 0 < b < ell-1 and a+b == ell+1
        assert pow(a, e, ell) == pow(b, e, ell) == 1 and a*b % ell != 1
        js = (2, 4, 6, 8, 10) if p % 4 == 1 else ()
        (symbol, digit), *moment_values = circular_symbols(p, ell, xi, (-k, *js))
        assert digit == expected_digit != 0
        case = {"p": p, "irregular_indices": [k], "ell": ell, "e": e, "xi": xi,
                "signed_dilations": terms, "signed_weights_mod_p": values,
                "B": B, "A": A, "delta": delta, "degree_bound": D,
                "first_bound_cubed": 108*p*B*D, "second_bound_numerator": 12*p*D,
                "retention_degree_bound": e*B, "retention_first_bound_cubed": 108*p*e*B*B,
                "retention_second_bound_numerator": 12*p*e*B,
                "minimum_common_points": p-2*s, "nonexceptional_wendt_pair": pair,
                "symbol": symbol, "symbol_digit": digit,
                "relative_sum_mod_p_cubed": relative_sum(p, k)}
        if js:
            assert k % 4 == 2
            moments = {j: 2*v % p for j, (_, v) in zip(js, moment_values, strict=True)}
            discriminant, checks = retention(p, moments)
            for positions in checks.values():
                assert all(row["euler_value"] != 1 or row["nonzero_moment"][1] for row in positions)
            case.update(moments=moments, fixed_discriminant=discriminant, retention=checks)
        cases.append(case)
        print(f"{p}: high-factor seed and character {k} verified at {ell} (digit {digit}).", flush=True)
    (ROOT/"second_case_sparse_dilation_seed_checks.json").write_text(
        json.dumps({"distinct_residue_witness_checks": witness_checks, "cases": cases}, indent=2)+"\n",
        encoding="utf-8", newline="\n"
    )


if __name__ == "__main__":
    main()
