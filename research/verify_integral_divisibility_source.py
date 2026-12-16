"""Exact finite checks for the integral divisibility and small-order manuscript."""

from math import isqrt, lcm

from verify_fifth_layer_functions import irregular_indices


def prime_by_trial_division(n):
    if n == 2:
        return True
    return n > 2 and n % 2 == 1 and all(n % d for d in range(3, isqrt(n) + 1, 2))


def verify_fifth_torsion_prime():
    p, q, zeta = 16843, 3037163447, 660522743
    assert prime_by_trial_division(p) and prime_by_trial_division(q)
    assert irregular_indices(p) == [p - 3]
    assert q == 180322 * p + 1
    assert pow(zeta, p, q) == 1 and zeta != 1
    products = [1, 1]
    z = zeta
    for i in range(1, p):
        for j, exponent in enumerate((2, 4)):
            products[j] = products[j] * pow(1 - z, pow(i, exponent, p), q) % q
        z = z * zeta % q
    symbols = [pow(value, 180322, q) for value in products]
    assert products == [391914628, 1653301997]
    assert symbols == [1, 1871381827]
    assert symbols[1] == pow(zeta, 6863, q)
    print(f"p={p}, fifth-layer prime={q}, products={products}, symbols={symbols}")


def verify_integral_square_prime():
    p, q = 16843, 567373297
    assert prime_by_trial_division(q)
    assert q == 2 * p**2 - 1 and (q + 1) % p**3 != 0
    assert q % p == p - 1 and 3 * ((q + 1) // p**2) < p
    print(f"p={p}, integral-square prime={q}, residue degree=2, short-divisor multiplier=2")


def verify_teichmuller_order_example():
    p, t = 1006003, 25315
    assert prime_by_trial_division(p)
    assert p - 1 == 2 * 3**2 * 55889 and prime_by_trial_division(55889)
    assert (t * t - t + 1) % p == 0 and pow(3, p - 1, p**2) == 1
    lift = pow(t, p, p**2)
    assert lift == 356990249895
    units = [lift, 1 - lift, 1 + lift, 2 - lift, 2 * lift - 1]
    assert all(pow(value, p - 1, p**2) == 1 for value in units)

    orders = []
    for value in units:
        order = p - 1
        for factor in (2, 3, 55889):
            while order % factor == 0 and pow(value, order // factor, p) == 1:
                order //= factor
        orders.append(order)
    assert orders == [6, 6, 503001, 1006002, 1006002]
    print(f"p={p}, t={t}, Teichmuller orders D2={lcm(*orders[:2])}, D5={lcm(*orders)}")


if __name__ == "__main__":
    verify_fifth_torsion_prime()
    verify_integral_square_prime()
    verify_teichmuller_order_example()
