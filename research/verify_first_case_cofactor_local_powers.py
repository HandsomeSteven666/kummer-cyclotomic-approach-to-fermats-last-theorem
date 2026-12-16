"""Check the local cofactor identities directly on finite-ring Fermat triples."""

from itertools import product
from math import prod


EXPONENTS = (5, 7, 11, 13, 17, 19, 23, 29, 37, 73, 109)


def valuation(value, prime, precision):
    if not value:
        return precision
    exponent = 0
    while exponent < precision and value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def divided_sum(left, right, p, modulus):
    """Evaluate (left**p+right**p)/(left+right) as an integer polynomial."""
    result = monomial = 1
    for _ in range(1, p):
        monomial = (-right * monomial) % modulus
        result = (left * result + monomial) % modulus
    return result


def cofactors(coords, p, modulus):
    assert sum(pow(a, p, modulus) for a in coords) % modulus == 0
    return [divided_sum(coords[(i + 1) % 3], coords[(i + 2) % 3], p, modulus)
            for i in range(3)]


def local_cube_table(p, w, unit):
    if p % 9 in (2, 5):
        return False
    if p % 9 in (4, 7):
        return w == 0
    if p % 9 == 1:
        return w == 0 or w >= 2
    assert p % 9 == 8
    return w >= 2 and unit % 9 in (1, 8)


def check_divisible_coordinate(q, p, w, scaled, unit):
    precision = max(9, 2 * w + 3)
    modulus = q**precision
    first = scaled * q**w
    u = (first * pow(unit, -1, modulus)) % modulus
    # On principal units taking a p-th root uses an inverse modulo q**precision.
    third = -unit * pow(1 + pow(u, p, modulus), pow(p, -1, modulus), modulus)
    coords = first, unit, third % modulus
    values = cofactors(coords, p, modulus)
    ci, cj, ck = values
    assert valuation(cj - ck, q, precision) == w + (q == 2)
    assert valuation(p**2 * cj * ck - ci**2, q, precision) == 2 * w

    if q == 2:
        assert ci % 8 == p % 8
        pair = [3, 7] if w == 1 else [5, 5] if w == 2 else [1, 1]
        assert sorted((cj % 8, ck % 8)) == pair
        # Raising units to odd p preserves every subgroup of 2-power powers.
        for m in range(1, 6):
            observed = all(value % 2**(m + 2) == 1 for value in values)
            assert observed == (w >= m + 2 and (p - 1) % 2**(m + 2) == 0)
        return

    depth = min(valuation(pow(value, q - 1, modulus) - 1, q, precision)
                for value in values) - 1
    expected = min(w, valuation(pow(p, q - 1, modulus) - 1, q, precision),
                   valuation(pow(unit, (p - 1) * (q - 1), modulus) - 1,
                             q, precision)) - 1
    assert depth == expected
    if q == 3:
        assert (depth >= 1) == local_cube_table(p, w, unit)


def check_three_units(p, sign, t1, t2):
    h = valuation(p - 1, 3, 10)
    c = (p - 1) // 3**h
    step = 3**(h + 1)
    precision = h + 4
    modulus = 3**precision
    root_exp = pow(p, -1, 2 * 3**(precision - 1))
    first, second = sign * (1 + 3*t1), sign * (1 + 3*t2)
    third = pow(-pow(first, p, modulus) - pow(second, p, modulus),
                root_exp, modulus)
    coords = (first, second, third)
    values = [pow(value, root_exp, modulus) for value in cofactors(coords, p, modulus)]
    digits = [(a * sign - 1) // 3 for a in coords]
    pinv = pow(p, -1, 3)
    assert sum(digits) % 3 == -pinv % 3
    assert sum(coords) % (3*step) == step * (sign*c*pinv % 3)
    for wi, digit in zip(values, digits):
        assert (wi - 1) % (3*step) == step * (c*pinv*(digit + pinv) % 3)
    assert len({wi % (3*step) for wi in values}) == 2
    assert (prod(values) - 1) % (3*step) == step * (-c % 3)
    depth = min(valuation(wi**2 - 1, 3, precision) for wi in values) - 1
    assert depth == h
    assert (depth >= 1) == local_cube_table(p, 0, first)


def check_orders(p, q, w, order, scaled):
    """Exercise all three residue orders using different local root choices."""
    precision = 2 * w + 3
    modulus = q**precision
    root_exp = pow(p, -1, modulus)
    group_order = (q - 1) * q**(precision - 1)
    for base in range(2, q):
        generator = pow(base, group_order // p**2, modulus)
        if pow(generator, p, q) != 1:
            break
    else:
        raise AssertionError("The residue group has no element of order p**2.")
    t0 = pow(generator, p**2 // order, modulus)
    r0 = pow(t0, p, modulus)
    first = q**w * scaled
    r = r0 * pow(1 + pow(first, p, modulus), root_exp, modulus) % modulus
    second = -r
    factor = (1 + first * pow(second, -1, modulus)) * pow(1 + first, -1, modulus)
    t = t0 * pow(r * pow(r0, -1, modulus) * factor, root_exp, modulus) % modulus
    ratio = r*t % modulus
    values = cofactors((first, second, 1), p, modulus)
    assert pow(ratio, p, modulus) == values[1] * pow(values[2], -1, modulus) % modulus
    v_linear = valuation(ratio - 1, q, precision)
    v_phi_p = valuation(divided_sum(ratio, -1, p, modulus), q, precision)
    v_phi_p2 = valuation(divided_sum(pow(ratio, p, modulus), -1, p, modulus),
                         q, precision)
    assert [v_linear, v_phi_p, v_phi_p2] == [
        w if expected == order else 0 for expected in (1, p, p**2)]


def main():
    with_divisible = 0
    for p, q, w in product(EXPONENTS, (2, 3, 5, 7, 11), range(1, 8)):
        if q == p:
            continue
        units = [t for t in range(1, 10) if t % q]
        for scaled, unit in product((1, -1), units):
            check_divisible_coordinate(q, p, w, scaled, unit)
            with_divisible += 1

    all_units = 0
    for p, sign, t1, t2 in product(EXPONENTS, (-1, 1), range(9), range(9)):
        check_three_units(p, sign, t1, t2)
        all_units += 1
    order_samples = 0
    for p, q in ((5, 101), (5, 251), (7, 197), (7, 491)):
        for w, order, scaled in product(range(1, 5), (1, p, p**2), (1, -1)):
            check_orders(p, q, w, order, scaled)
            order_samples += 1
    for p in (7, 11, 19, 23):
        for left, right, level in product((1, 3, 5, 7), (1, 3, 5, 7), range(2, 7)):
            exponent = p**(level - 1)
            phi = divided_sum(pow(left, exponent, 4), -pow(right, exponent, 4), p, 4)
            assert phi * pow(p, -1, 4) % 4 == left * right % 4
    print(f"Verified {with_divisible} divisible-coordinate triples and "
          f"{all_units} three-unit triples for {len(EXPONENTS)} prime exponents, "
          f"plus {order_samples} residue-order and 320 parity tests.")


if __name__ == "__main__":
    main()
