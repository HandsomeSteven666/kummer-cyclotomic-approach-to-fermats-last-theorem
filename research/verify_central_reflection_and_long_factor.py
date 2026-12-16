"""Check reflected modules, conductor moments, and actual cyclotomic periods."""

from itertools import product
from math import comb, gcd, prod

from flint import fmpz_mod_poly_ctx, fq_default_ctx, nmod_mat
from sympy import isprime, n_order, primitive_root

from verify_central_cyclic_lift_and_norm_row import gauss_unit_genus_value


def check_module_models(p):
    e = p - 1
    checked = 0
    for t in (2, 3):
        for real_lengths in product((1, 2, e - 1, e, e + 1), repeat=t - 1):
            lengths = (e,) + tuple(min(m, e) for m in real_lengths)
            mu = sum(a - 1 for a in lengths[1:])
            dimension = sum(lengths)
            k = sum(real_lengths) - 1
            for image_lengths in product(*(range(a) for a in lengths)):
                columns = []
                for a, image_length in zip(lengths, image_lengths):
                    for j in range(a):
                        start = e - image_length + j
                        columns.append([int(i == start) for i in range(e)])
                matrix = nmod_mat(list(map(list, zip(*columns))), p)
                kernel, nullity = matrix.nullspace()
                d = matrix.rank()
                ranks = []
                for j in range(e):
                    rows = []
                    offset = 0
                    for a in lengths:
                        rows.extend(
                            [int(kernel[i, c]) for c in range(nullity)]
                            for i in range(offset, offset + max(0, a - j))
                        )
                        offset += a
                    ranks.append(nmod_mat(rows, p).rank())

                assert nullity == dimension - d == e + t - 1 + mu - d
                assert ranks[0] - ranks[1] == t
                q = ranks[1] - ranks[2]
                long = ranks[e - 1]
                full_image = max(b for a, b in zip(lengths, image_lengths) if a == e)
                short_image = max((b for a, b in zip(lengths, image_lengths) if a < e), default=0)
                expected = sum(a == e for a in lengths) - int(full_image > short_image)
                assert long == expected
                v = k + e - image_lengths[0]
                if q == 1:
                    assert (long != 0) == (d == mu) == (v >= t + e - 2)
                if long:
                    assert v >= t + e + q - 3
                checked += 1
    return checked


def residue_characters(p, primes, weights):
    tables = []
    for ell, weight in zip(primes, weights):
        generator = int(primitive_root(ell))
        table = [0] * ell
        value = 1
        for exponent in range(ell - 1):
            table[value] = exponent * weight % p
            value = value * generator % ell
        tables.append(table)
    conductor = prod(primes)
    return [
        sum(table[x % ell] for ell, table in zip(primes, tables)) % p
        if gcd(x, conductor) == 1 else None
        for x in range(conductor)
    ]


def harmonic_coefficients(p, conductor, eta):
    harmonic = [0, 0]
    for r in range(1, p - 1):
        harmonic.append((harmonic[-1] + pow(r, -1, p)) % p)
    floor_harmonic = harmonic[1:] + [0]
    coefficients = [0] * p
    floor_coefficients = [0] * p
    for x, value in enumerate(eta):
        if value is None:
            continue
        coefficients[-value % p] += harmonic[x % p]
        floor_coefficients[-value % p] += floor_harmonic[p * x // conductor]
    mod_p = [value % p for value in coefficients]
    assert mod_p == [value % p for value in floor_coefficients]
    return mod_p


def stickelberger_coefficients(p, conductor, eta, digits):
    modulus = p ** (digits + 1)
    omega_inverse = [0] + [
        pow(pow(r, p**digits, modulus), -1, modulus) for r in range(1, p)
    ]
    coefficients = [0] * p
    for x, value in enumerate(eta):
        if value is None:
            continue
        for j in range(p):
            a = x + j * conductor
            coefficients[-value % p] += a * omega_inverse[a % p]
    assert all(value % p == 0 for value in coefficients)
    mod_digits = p**digits
    inverse = pow(conductor, -1, mod_digits)
    return [(value % modulus // p * inverse) % mod_digits for value in coefficients]


def pi_coefficients(p, coefficients, digits):
    reduced = [value - coefficients[-1] for value in coefficients[:-1]]
    return [
        sum(reduced[i] * comb(i, j) for i in range(j, p - 1)) % p**digits
        for j in range(p - 1)
    ]


def check_period_identity(p, primes, eta, theta):
    conductor = prod(primes)
    degree = int(n_order(p, conductor))
    residue_size = p**degree
    field = fq_default_ctx(p, degree)
    ring = fmpz_mod_poly_ctx(p * p)
    modulus = ring([int(c) for c in field.modulus().coeffs()])
    for offset in range(200):
        z = (field.gen() + offset) ** ((residue_size - 1) // conductor)
        if z and all(z ** (conductor // ell) != 1 for ell in primes):
            break
    else:
        raise AssertionError((p, conductor, degree))
    lifted = ring(z.to_list()).pow_mod(residue_size, modulus)
    assert lifted.pow_mod(conductor, modulus) == 1

    periods = [ring([1]) for _ in range(p)]
    gauss = [field.zero() for _ in range(p)]
    root_power = ring([1])
    z_power = field.one()
    for value in eta:
        if value is not None:
            periods[value] = periods[value] * (1 - root_power) % modulus
            gauss[value] += z_power
        root_power = root_power * lifted % modulus
        z_power *= z
    assert all(period.degree() == 0 for period in periods)
    readings = [(pow(int(period[0]), p - 1, p * p) - 1) // p for period in periods]
    assert sum(gauss, field.zero()) == (-1)**len(primes)
    for s in range(p):
        assert sum((g * theta[(s - j) % p] for j, g in enumerate(gauss)), field.zero()) == readings[s]
    return readings


def main():
    models = sum(check_module_models(p) for p in (5, 7))
    print(f"{models} explicit kernels checked for long-factor and precision tests")

    p = 5
    for primes, weights, expected in (
        ((251,), (1,), (0, 4, 3, 2)),
        ((21001,), (1,), (0, 0, 1, 4)),
        ((28001,), (1,), (0, 4, 4, 3)),
        ((101, 151), (1, 3), None),
    ):
        conductor = prod(primes)
        eta = residue_characters(p, primes, weights)
        assert eta[p] == 0
        harmonic = harmonic_coefficients(p, conductor, eta)
        assert harmonic == stickelberger_coefficients(p, conductor, eta, 1)
        pi = pi_coefficients(p, harmonic, 1)
        if expected is not None:
            assert tuple(pi) == expected
            assert pi[1] == gauss_unit_genus_value(p, primes[0])
        readings = check_period_identity(p, primes, eta, harmonic)
        if len(primes) == 2:
            first, second = primes
            cross_first = residue_characters(p, (first,), weights[:1])[second % first]
            cross_second = residue_characters(p, (second,), weights[1:])[first % second]
            genus = nmod_mat([[-cross_second, cross_second], [cross_first, -cross_first]], p)
            assert (cross_first, cross_second) == (4, 2) and genus.rank() == 1
            period_pi = pi_coefficients(p, readings, 1)
            order_in_augmentation = next(i for i, value in enumerate(period_pi) if value) - 1
            unit_rank = p - 1 - order_in_augmentation
            assert unit_rank == 2
            assert p + len(primes) - 2 - unit_rank == 3
        print(f"p={p}, conductor={conductor}: mod p moments {pi}, period logs {readings}")

    ell = 989251
    assert isprime(ell) and ell % p**3 == 1
    eta = residue_characters(p, (ell,), (1,))
    assert eta[p] == 0
    harmonic = harmonic_coefficients(p, ell, eta)
    assert harmonic == [3] * p
    theta = stickelberger_coefficients(p, ell, eta, 2)
    assert [value % p for value in theta] == harmonic
    pi = pi_coefficients(p, theta, 2)
    assert pi == [10, 0, 5, 0]
    print(f"p={p}, conductor={ell}: group coefficients {theta}, "
          f"uniformizer coefficients {pi} modulo {p**2}")


if __name__ == "__main__":
    main()
