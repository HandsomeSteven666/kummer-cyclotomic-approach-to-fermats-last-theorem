"""Verify the reciprocal and three-orbit cumulant elimination certificates."""

import hashlib
import json
from math import factorial, gcd
from pathlib import Path

from flint import fmpz_poly
from sympy import Matrix, Poly, primerange, symbols


ROOT = Path(__file__).resolve().parent


def divisor_certificate(polynomials):
    certificate = 0
    for i, polynomial in enumerate(polynomials):
        if polynomial.degree() == 0:
            certificate = gcd(certificate, int(polynomial[0]))
        if polynomial:
            for previous in polynomials[:i]:
                if previous:
                    certificate = gcd(certificate, int(previous.resultant(polynomial)))
    return certificate


def main():
    t, z, sigma = symbols("t z sigma")
    powers = []
    s = fmpz_poly([0, 1])
    zero = fmpz_poly(0)
    next_power = [fmpz_poly(1), zero, zero]
    coefficients = [1]
    direct = Poly(t, t)
    remainders = []
    reciprocal = []
    cross_checks = 0
    for m in range(3, 152, 2):
        while len(powers) < len(coefficients):
            powers.append(next_power)
            a, b, c = next_power
            next_power = [c, a-3*c, b+s*c]
        hs = [sum((a*r[i] for a, r in zip(coefficients, powers)), zero)
              for i in range(3)]
        certificate = divisor_certificate(hs)
        assert certificate > 0
        large_part = certificate
        small_factors = {}
        for p in map(int, primerange(2, m+1)):
            while large_part % p == 0:
                large_part //= p
                small_factors[p] = small_factors.get(p, 0)+1
        assert large_part == (31**2 if m == 29 else 1), (m, large_part)
        remainders.append({"m": m, "gcd_small_prime_exponents": small_factors,
                           "part_with_prime_factors_above_m": large_part})

        if m <= 29:
            for _ in range(2):
                direct = Poly(t*(1-t), t)*direct.diff()
            invariant = Poly.from_list(list(reversed(coefficients)), z).as_expr()
            reconstructed = Poly(t*(1-t)*(1-2*t)*invariant.subs(z, t*(1-t)), t)
            assert direct == reconstructed
            remainder = Poly(invariant, z).rem(Poly(z**3-sigma*z**2+3*z-1, z))
            alternate_gcd = 0
            alternate = []
            for i, h in enumerate(hs):
                rebuilt = sum(int(c)*sigma**j for j, c in enumerate(h.coeffs()))
                term = Poly(remainder.nth(i), sigma)
                assert term == Poly(rebuilt, sigma)
                if term.degree() == 0:
                    alternate_gcd = gcd(alternate_gcd, int(term.LC()))
                elif term:
                    for other in alternate:
                        n, k = term.degree(), other.degree()
                        rows = [[0]*i + term.all_coeffs() + [0]*(k-1-i)
                                for i in range(k)]
                        rows.extend([0]*i + other.all_coeffs() + [0]*(n-1-i)
                                    for i in range(n))
                        alternate_gcd = gcd(alternate_gcd, int(Matrix(rows).det(method="bareiss")))
                    alternate.append(term)
            assert alternate_gcd == certificate
            a_poly = direct.exquo(Poly(t*(1-t), t))
            flipped = Poly.from_list(list(reversed(a_poly.all_coeffs())), t)
            result = abs(int(a_poly.resultant(flipped)))
            assert 0 < result <= factorial(m-1)**(2*(m-2))
            reciprocal.append({"m": m, "digits": len(str(result))})
            cross_checks += 1

        previous = coefficients
        coefficients = [
            (j+1)**2*(previous[j] if j < len(previous) else 0)
            -(j+1)*(4*j+2)*(previous[j-1] if j else 0)
            for j in range(len(previous)+1)
        ]
    assert (pow(2, 30, 31**2)-1)//31 == 6
    sources = ("FIRST_CASE_CUMULANT_RESULTANTS.md", "FIRST_CASE_PAIRED_SPECTRUM.md",
               "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md", "first_case_cumulant_resultant_checks.py")
    report = {
        "six_point_odd_weights": [3, 151],
        "integer_certificates": remainders,
        "independent_reconstruction_checks": cross_checks,
        "reciprocal_resultant_examples": reciprocal,
        "base_2_quotient_at_31": 6,
        "full_FLT_proved": False,
        "input_sha256": {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest()
                         for n in sources},
    }
    (ROOT/"first_case_cumulant_resultant_checks.json").write_text(
        json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(f"{len(remainders)} invariant certificates, {cross_checks} reconstructions, "
          "only remaining prime factor: 31 at weight 29")


if __name__ == "__main__":
    main()
