"""Check explicit circular-unit lifts in the local field at p."""

import hashlib
import json
from pathlib import Path

from flint import nmod_poly

from teichmuller_depth_scan import primitive_root


ROOT = Path(__file__).resolve().parent


def twisted_unit(p, k):
    modulus = p**3
    x = nmod_poly([0, 1], modulus)
    phi = sum(x**(p*j) for j in range(p))
    reverse_inverse = phi.reverse().inverse_series_trunc(phi.degree()+1)
    g = primitive_root(p)
    phase = (1-g)*pow(2, -1, p*p) % (p*p)
    raw = nmod_poly([1], modulus)
    for j in range(p):
        a = 1+p*j
        eta = sum(x**(a*(phase+i) % (p*p)) for i in range(g)) % phi
        raw = raw * eta.pow_mod((1-p*j) % (p*p), phi, reverse_inverse) % phi
    projected = nmod_poly([1], modulus)
    coefficients = [int(c) for c in raw.coeffs()]
    for a in range(1, p):
        delta = pow(a, p, p*p)
        transported = [0] * (p*p)
        for j, coefficient in enumerate(coefficients):
            transported[delta*j % (p*p)] = coefficient
        conjugate = nmod_poly(transported, modulus) % phi
        exponent = pow(p-1, -1, p*p)*pow(delta, -k, p*p) % (p*p)
        projected = projected * conjugate.pow_mod(exponent, phi, reverse_inverse) % phi
    # Prime-to-p powering removes the residue-field unit without affecting the test.
    normalized = projected.pow_mod(p-1, phi, reverse_inverse)
    return normalized.compose(x+1), phi.compose(x+1)


def first_term(polynomial, p, e, cutoff):
    best, leading = cutoff, 0
    for j, coefficient in enumerate(polynomial.coeffs()):
        coefficient = int(coefficient)
        if not coefficient:
            continue
        valuation = 0
        while coefficient % p == 0:
            coefficient //= p
            valuation += 1
        if e*valuation+j < best:
            best, leading = e*valuation+j, coefficient % p
    return best, leading


def local_power_test(unit, phi, p):
    e = phi.degree()
    cutoff = 2*e+p+1
    x = nmod_poly([0, 1], p**3)
    residual = unit-1
    cancellations = []
    for d in range(2, p):
        expected = e+p*d
        depth, digit = first_term(residual, p, e, cutoff)
        if depth < expected:
            return False, depth, cancellations
        if depth == expected:
            basis = (1+x**d).pow_mod(p*p, phi)-1
            basis_depth, basis_digit = first_term(basis, p, e, cutoff)
            assert basis_depth == expected
            multiple = digit*pow(basis_digit, -1, p) % p
            residual -= multiple*basis
            cancellations.append([d, multiple])
    depth, _ = first_term(residual, p, e, cutoff)
    return depth == cutoff, depth, cancellations


def verify_filtration(p):
    x = nmod_poly([0, 1], p**3)
    phi = sum(x**(p*j) for j in range(p)).compose(x+1)
    for d in range(2, p):
        power = (1+x**d).pow_mod(p*p, phi)
        assert local_power_test(power, phi, p) == (True, 2*phi.degree()+p+1, [[d, 1]])
    assert not local_power_test(1+x, phi, p)[0]


def main():
    for p in (3, 5, 7, 11):
        verify_filtration(p)
    results = []
    for p, k in ((37, 32), (59, 44), (67, 58)):
        normalized, phi = twisted_unit(p, k)
        is_power, depth, cancellations = local_power_test(normalized, phi, p)
        assert not is_power and depth == 2*phi.degree()+k
        results.append({"p": p, "k": k, "local_p_squared_power": is_power,
                        "obstruction_depth": depth, "cancellations": cancellations})
    sources = (Path(__file__).name, "FIRST_CASE_EXPLICIT_ARTIN_LIFT.md",
               "FIRST_CASE_HIGHER_ARTIN_CORRECTION.md", "teichmuller_depth_scan.py")
    result = {"filtration_control_primes": [3, 5, 7, 11], "local_tests": results,
              "sha256": {s: hashlib.sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/"first_case_explicit_artin_lift_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(results)


if __name__ == "__main__":
    main()
