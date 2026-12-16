"""Recheck the third-digit trace and the real norm-unit pairing."""

from itertools import product
from math import prod

from flint import fq_default_ctx

from verify_anchored_rational_norm import log_mod, residue_prime, residue_root
from verify_central_cyclic_lift_and_norm_row import gauss_unit_genus_value
from verify_central_reflection_and_long_factor import (
    check_period_identity,
    harmonic_coefficients,
    residue_characters,
)


def check_third_values(p, r, residue_degree):
    ell = residue_prime(p, r, residue_degree)
    q = ell**residue_degree
    extension_degree = p if r == 2 else 1
    size = q**extension_degree
    field = fq_default_ctx(ell, residue_degree * extension_degree)
    mod3 = p**3
    xi_three = residue_root(field, size, mod3, p)
    xi_two = xi_three**p
    zeta = xi_three ** (p**2)
    exponent = (size - 1) // mod3
    depth = log_mod(q, p, 5) // p**2
    raw = (q - 1) // p**2
    assert (depth - raw) % mod3 == (
        p**2 * ((p - 1) // 2) * raw**2 if r == 2 else 0
    ) % mod3
    checked = carries = 0
    kappas = (((p - 1) // 2, p - 1, -(p - 1) // 2), (p - 1, (p - 1) // 2, (p - 1) // 2))
    for (ka, kb, kc), rho_a, rho_b in product(kappas, (0, 1, p - 1), (0, 1, p - 1)):
        readings = []
        for b in (ka + p * rho_a, kb + p * rho_b, kc):
            theta = xi_three**b
            assert theta**p == xi_two**b
            if r == 2:
                index = b * exponent % mod3
                observed = theta**exponent
                assert theta**q != theta and theta ** (q**p) == theta
            else:
                conjugates = [theta * zeta**j for j in range(p)]
                assert prod(conjugates) == xi_two**b
                index = p * b * exponent % mod3
                observed = prod(u**exponent for u in conjugates)
            assert observed == xi_three**index == xi_three ** (b * depth)
            readings.append(index)
            checked += 1
        expected = p * (rho_a - rho_b) * depth
        assert (readings[0] - readings[1] - readings[2] - expected) % mod3 == 0
        reduced = p * ((rho_a - rho_b) % p) * depth
        if rho_a < rho_b:
            assert ((reduced - expected) % mod3 != 0) == (r == 2)
            carries += int(r == 2)
    return checked, carries


def check_norm_divisor(p):
    checked = 0
    for a, b, c in product((-p - 1, 0, 1, p, p + 1), repeat=3):
        ideal = [a + b * k + c * k**2 for k in range(p)]
        norm = sum(ideal)
        discrepancy = [ideal[k - 1] - ideal[k] for k in range(p)]
        corrected = [
            norm + sum(r * discrepancy[(k - r) % p] for r in range(p))
            for k in range(p)
        ]
        assert corrected == [p * term for term in ideal]
        for w in (1, p - 1, p, 2 * p + 1):
            assert (w * sum(range(p))) % p == 0
        checked += 1
    return checked


def check_real_norm_genus_value(p, ell):
    eta = residue_characters(p, (ell,), (1,))
    harmonic = harmonic_coefficients(p, ell, eta)
    periods = check_period_identity(p, (ell,), eta, harmonic)
    # N(pi_F)=ell and its divisor is the ramified prime, so B=1 in (8).
    logarithms = [
        sum(r * periods[(s + r) % p] for r in range(p)) % p
        for s in range(p)
    ]
    assert len(set(logarithms)) == 1
    h = gauss_unit_genus_value(p, ell)
    assert (h + logarithms[0]) % p == 0
    current = periods
    depth = 0
    while len(set(current)) != 1:
        current = [(current[(s - 1) % p] - current[s]) % p for s in range(p)]
        depth += 1
        assert depth <= p - 2
    assert current[0] != 0
    length = p - 1 - depth
    if length == 1:
        assert (current[0] + h) % p == 0
    return h, logarithms[0], length, current[0]


def check_descent_exponents(p):
    tau_power = [1] + [0] * (p - 1)
    for power in range(1, p):
        tau_power = [(tau_power[(s + 1) % p] - tau_power[s]) % p for s in range(p)]
        if power == p - 2:
            assert tau_power == [(s - 1) % p for s in range(p)]
    assert tau_power == [1] * p


def main():
    primes = (5, 7, 11, 13)
    checks = [check_third_values(p, r, f) for p, r, f in product(primes, (2, 3, 4), (1, 2))]
    print(f"{sum(a for a, _ in checks)} third residue readings, "
          f"{sum(b for _, b in checks)} signed shallow carries checked")
    divisors = sum(check_norm_divisor(p) for p in primes)
    print(f"{divisors} norm-divisor corrections checked")
    for p in primes:
        check_descent_exponents(p)
    for ell in (251, 21001, 28001):
        h, local, length, top = check_real_norm_genus_value(5, ell)
        print(f"p=5, conductor={ell}: weak genus value {h}, real local norm value {local}, "
              f"length {length}, top period-log value {top}")


if __name__ == "__main__":
    main()
