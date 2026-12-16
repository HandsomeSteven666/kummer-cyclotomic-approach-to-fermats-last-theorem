"""Test the direction matrix and q-adic valuations on local Fermat branches."""

from math import gcd

from verify_true_cofactor_cusp_corrections import is_prime, lift_root, valuation


def matrix_rank(rows, p):
    work = [row[:] for row in rows]
    rank = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(work)) if work[i][col] % p), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        inverse = pow(work[rank][col], -1, p)
        work[rank] = [(x * inverse) % p for x in work[rank]]
        for i in range(rank + 1, len(work)):
            coeff = work[i][col]
            work[i] = [(x - coeff * y) % p for x, y in zip(work[i], work[rank])]
        rank += 1
    return rank


def cofactor_roots(p, q, w, e, r, precision):
    modulus = q**precision
    first_root = next(i for i in range(2, q) if pow(i, p, q) == 1)
    zeta = lift_root(1, first_root, p, q, precision)
    t = q**w
    z = lift_root(1 + t**p, 1, p, q, precision)
    m = lift_root(1 + t, 1, p, q, precision)
    v_unit = lift_root(z - t, 1, p, q, precision)
    average = sum(pow(z, j, modulus) for j in range(p)) * pow(p, -1, modulus)
    central = lift_root(average, 1, p, q, precision) * pow(zeta, r, modulus) % modulus
    epsilon = pow(zeta, e, modulus)
    first = z * pow(m, -1, modulus) % modulus
    second = pow(epsilon * v_unit, -1, modulus)
    x_numerator = (p * central * (m - epsilon * v_unit)) % modulus
    if e == 0:
        assert x_numerator % t == 0
        x = (x_numerator // t) * pow(2, -1, modulus) % (modulus // t)
    else:
        x = None
    return first, second, central, x


def phi_pair(numerator, denominator, p, q, precision):
    modulus = q**precision
    phi = sum(pow(numerator, i, modulus) * pow(denominator, p - 1 - i, modulus)
              for i in range(p))
    return phi * pow(p, -1, modulus) % modulus


def check_directions(p, q, w):
    precision = 4 * w + 5
    modulus = q**precision
    zeta = next(i for i in range(2, q) if pow(i, p, q) == 1)
    unit_exponent = q - 1
    while unit_exponent % p == 0:
        unit_exponent //= p
    for e in range(p):
        for r in range(p):
            first, second, central, _ = cofactor_roots(p, q, w, e, r, precision)
            assert (second * pow(first, -1, q)) % q == pow(zeta, -e, q)
            assert (central * pow(first, -1, q)) % q == pow(zeta, r, q)
            if e and r and (r + e) % p:
                images = {pow(y, unit_exponent, q) for y in (first, second, central)}
                assert len(images) == 3
            values = [phi_pair(central * pow(second, j, modulus),
                               pow(first, j + 1, modulus), p, q, precision)
                      for j in range(p)]
            values.append(phi_pair(second, first, p, q, precision))
            expected = [w * ((r - e * j) % p != 0) for j in range(p)] + [w * (e != 0)]
            assert [valuation(n, q, precision) for n in values] == expected
    return p * p


def check_local_digits(p, q, w, true_family):
    precision = 4 * w + 10
    modulus = q**precision
    first, second, central, x = cofactor_roots(p, q, w, 0, 1, precision + w)
    primitive_phase_exponent = 1
    period = q - 1
    for d in range(4):
        vals = []
        for digit in range(q):
            exponent = primitive_phase_exponent + period * digit
            if true_family:
                numerator = x * pow(second, p * exponent, modulus)
                denominator = pow(first, p * exponent, modulus)
            else:
                numerator = central * pow(second, exponent, modulus)
                denominator = pow(first, exponent + 1, modulus)
            residue = phi_pair(numerator, denominator, p, q, precision)
            assert residue % (q**(w + d)) == 0
            vals.append(residue // q**(w + d) % q)
        assert len(set(vals)) == q
        primitive_phase_exponent += vals.index(0) * period
        period *= q


def check_multiple_external_primes():
    # A rational arithmetic model for the exponent family, not a global Fermat point.
    p, q0, first, second, central = 5, 11, 1, 26, 201
    assert gcd(second, central) == 1
    assert pow(second, p, q0) == pow(central, p, q0) == 1
    assert pow(second, p, q0**2) != 1 and pow(central, p, q0**2) != 1
    max_j = 600
    witnesses = [[] for _ in range(max_j + 1)]
    for r in range(2 * p + 1, 3000, 2 * p):
        if not is_prime(r) or r == q0 or (second * central) % r == 0:
            continue
        if pow(r, (q0 - 1) // p, q0) == 1:
            continue
        modulus = r * r
        numerator = central
        for j in range(1, max_j + 1):
            numerator = numerator * second % modulus
            if numerator % r == 1 or pow(numerator, p, r) != 1:
                continue
            if pow(numerator, p, modulus) != 1:
                witnesses[j].append(r)
    chosen = max(range(1, max_j + 1), key=lambda j: len(witnesses[j]))
    assert len(witnesses[chosen]) >= 4
    for r in witnesses[chosen]:
        assert valuation(phi_pair(central * second**chosen, first, p, r, 2), r, 2) == 1
    print(f"Rational test family: exponent {chosen}, exact simple witnesses {witnesses[chosen]}.")


if __name__ == "__main__":
    for p in (5, 7, 11, 13, 37):
        rows = [[int(i != j) for j in range(p + 1)] for i in range(p + 1)]
        assert matrix_rank(rows, p) == p
        assert matrix_rank(rows + [[2] + [1] * p], p) == p + 1
        projective = [[1, 0]] + [[j, -1] for j in range(p)]
        for i, row in enumerate(projective):
            for other in projective[i + 1:]:
                assert matrix_rank([row, other], p) == 2
    branches = 0
    for p, q in [(5, 11), (5, 101), (7, 29), (7, 197), (11, 23), (13, 53)]:
        for w in (1, 2):
            branches += check_directions(p, q, w)
            for true_family in (False, True):
                check_local_digits(p, q, w, true_family)
    print(f"{branches} local branch/depth pairs; all direction valuations and four lifted digits passed.")
    check_multiple_external_primes()
