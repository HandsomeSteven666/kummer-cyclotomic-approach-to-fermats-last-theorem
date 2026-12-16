"""Verify the local phase identities and the three Artin digit changes."""

from itertools import combinations, product
from math import prod

from flint import fq_default_ctx

from verify_anchored_rational_norm import log_mod, residue_prime, residue_root, valuation


def inverse_teichmuller_weights(p, weight=1, precision=5):
    modulus = p**precision
    teichmuller_exponent = p ** (precision - 1)
    lower = [
        pow(pow(t, teichmuller_exponent, modulus), -weight, modulus)
        for t in range(1, (p + 1) // 2)
    ]
    if weight % 2:
        return lower + [-coefficient for coefficient in reversed(lower)]
    assert sum(lower) % modulus == 0
    lower[1] -= sum(lower)
    return lower + list(reversed(lower))


def cusp_products(zeta, p, cusp, precision):
    weights = inverse_teichmuller_weights(p, precision=precision)
    roots = [zeta**t for t in range(1, p)]
    a, b = (-1, 0) if cusp == 0 else (0, -1)
    side_a = prod((a + root)**weight for root, weight in zip(roots, weights))
    side_b = prod((b + root)**weight for root, weight in zip(roots, weights))
    central = prod(
        ((a + root * b) / (1 - root))**weight for root, weight in zip(roots, weights)
    )
    return side_a, side_b, central


def signed_root(candidate, powered, power):
    if candidate**power != powered:
        candidate = -candidate
    assert candidate**power == powered
    return candidate


def check_local_phases(p, r, f, ell, layer=3):
    q = ell**f
    assert valuation(q - 1, p) == r
    field = fq_default_ctx(ell, f)
    order = p**layer
    previous_places = p ** (layer - 2)
    last_place = p * previous_places
    xi = residue_root(field, q, order, p)
    xi_two = xi**previous_places
    zeta = xi_two**p
    e = p - 1
    unit_exponent = (q - 1) // order
    cusp_count = 0
    phase_count = 0
    for cusp in (0, 1):
        a_power, b_power, central_power = cusp_products(zeta, p, cusp, 2 * layer - 1)
        kappa_a, kappa_b = (e // 2, e) if cusp == 0 else (e, e // 2)
        kappa_c = kappa_a - kappa_b
        s = signed_root(xi**kappa_c, central_power, last_place)
        t_c = s**previous_places
        c_symbol = t_c**unit_exponent
        s_symbol = s**unit_exponent
        assert s_symbol == xi**(kappa_c * unit_exponent)
        cusp_count += 1
        for phase_a, phase_b in product((0, 1, p - 1), repeat=2):
            t_a = signed_root(xi_two**(kappa_a + p * phase_a), a_power, p)
            t_b = signed_root(xi_two**(kappa_b + p * phase_b), b_power, p)
            g = t_a / (t_b * t_c)
            rho = (phase_a - phase_b) % p
            assert g == zeta**rho or g == -zeta**rho
            assert g**unit_exponent == xi**(last_place * rho * unit_exponent)
            a_symbol = t_a**unit_exponent
            b_symbol = t_b**unit_exponent
            for shift in (0, 1, p - 1):
                moved = xi ** pow(1 + p * shift, -1, order)
                scale = last_place * shift * unit_exponent
                for symbol, kappa, phase in (
                    (a_symbol, kappa_a, phase_a),
                    (b_symbol, kappa_b, phase_b),
                    (c_symbol, kappa_c, 0),
                ):
                    before = previous_places * (kappa + p * phase) * unit_exponent
                    assert symbol == xi**before
                    assert symbol == moved**(before + scale * kappa)
                assert g**unit_exponent == moved**(last_place * rho * unit_exponent)
                phase_count += 1
    return cusp_count, phase_count


def check_joint_image(p):
    e = p - 1
    half = pow(2, -1, p)
    image = set()
    for x, y in product(range(p), repeat=2):
        row_a = e * (half * x - y) % p
        row_b = e * (x - half * y) % p
        central = -e * half * (x + y) % p
        assert (row_a - row_b) % p == central
        image.add((row_a, row_b))
    assert len(image) == p * p
    return len(image)


def check_central_log(p, prime_data, layer=3):
    modulus = p ** (2 * layer)
    e = p - 1
    checks = 0
    for pair in combinations(prime_data, 2):
        for weights in ((1, 2), (2, p), (p, p + 1)):
            mv = prod(pow(ell, w, modulus) for (_, f, ell), w in zip(pair, weights))
            residue_sum = sum(
                (e // f) * w * (ell**f - 1) for (_, f, ell), w in zip(pair, weights)
            )
            assert log_mod(pow(mv, e, modulus), p, 2 * layer) == residue_sum % modulus
            checks += 1
    return checks


def check_fixed_units(p, f, ell):
    q = ell**f
    field = fq_default_ctx(ell, f)
    zeta = residue_root(field, q, p, p)
    roots = [zeta**t for t in range(1, p)]
    lambdas = [1 - root for root in roots]
    ratios = [previous / current for previous, current in zip(lambdas, lambdas[1:])]
    beta_at_central_prime = [(root - zeta) / lam for root, lam in zip(roots[1:], lambdas[1:])]
    weights = inverse_teichmuller_weights(p)
    unit = prod(ratio**d for ratio, d in zip(ratios, weights[1:]))
    normalized_projection = prod(
        beta**(d - 1) for beta, d in zip(beta_at_central_prime, weights[1:])
    )
    assert normalized_projection == -zeta**-1 * (-zeta)**(1 - p) * unit
    checks = 1
    for k in range(2, p - 2, 2):
        even_weights = inverse_teichmuller_weights(p, k)
        odd_weights = inverse_teichmuller_weights(p, p - k)
        v_k = prod(lam**d for lam, d in zip(lambdas, even_weights))
        for a, b in ((-1, 0), (0, -1)):
            projection = prod(
                ((a + root * b) / lam)**d
                for root, lam, d in zip(roots, lambdas, even_weights)
            )
            assert projection == v_k**-1
            checks += 1
        exponents = [even - odd for even, odd in zip(even_weights[1:], odd_weights[1:])]
        projected_quotient = prod(beta**d for beta, d in zip(beta_at_central_prime, exponents))
        assert projected_quotient == prod(ratio**d for ratio, d in zip(ratios, exponents))
        checks += 1
    return checks


def main():
    cusps = 0
    phases = 0
    joint_images = 0
    log_sums = 0
    fixed_units = 0
    for p in (5, 7, 11, 13):
        prime_data = [(r, f, residue_prime(p, r, f)) for r, f in product((3, 4), (1, 2))]
        for r, f, ell in prime_data:
            cusp_count, phase_count = check_local_phases(p, r, f, ell)
            cusps += cusp_count
            phases += phase_count
            fixed_units += check_fixed_units(p, f, ell)
        joint_images += check_joint_image(p)
        log_sums += check_central_log(p, prime_data)
    deeper_phases = 0
    deeper_logs = 0
    for p, layer in product((5, 7), (4, 5)):
        prime_data = [
            (r, f, residue_prime(p, r, f)) for r, f in product((layer, layer + 1), (1, 2))
        ]
        for r, f, ell in prime_data:
            _, phase_count = check_local_phases(p, r, f, ell, layer=layer)
            deeper_phases += phase_count
        deeper_logs += check_central_log(p, prime_data, layer=layer)
    print(f"Cusp evaluations: {cusps}; finite-field phase variations: {phases}; "
          f"joint digit pairs: {joint_images}; central logarithm sums: {log_sums}; "
          f"fixed-unit projections: {fixed_units}")
    print(f"Higher-layer phase variations: {deeper_phases}; "
          f"higher-layer central logarithm sums: {deeper_logs}")


if __name__ == "__main__":
    main()
