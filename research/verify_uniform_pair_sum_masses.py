"""Exact checks for the local parameter and the numerical bounds in the pair-sum estimate."""

from fractions import Fraction


def multiply(a, b):
    return [sum(a[j] * b[k - j] for j in range(k + 1)) for k in range(len(a))]


def unit_power(a, exponent):
    """Solve a B' = exponent a' B with B(0)=1, over the rationals."""
    assert a[0] == 1
    out = [Fraction(1)]
    for k in range(1, len(a)):
        out.append(sum(((exponent + 1) * j - k) * a[j] * out[k - j]
                       for j in range(1, k + 1)) / k)
    return out


def check_parameter(p):
    depth = 3 * p + 2
    one = [Fraction(1)] + [Fraction(0)] * depth
    one_minus_w = one.copy()
    one_minus_w[1] = -1
    radicand = one + [Fraction(0)] * p
    radicand[p] = -1
    t_long = unit_power(radicand, Fraction(1, p))
    t = t_long[:depth + 1]
    v = [-p * t_long[k + p] for k in range(depth + 1)]
    t_plus_w = t.copy()
    t_plus_w[1] += 1
    inv = unit_power(one_minus_w, -1)
    z = unit_power(multiply(v, inv), Fraction(1, p))
    u = unit_power(multiply(t_plus_w, inv), Fraction(1, p))
    assert multiply(unit_power(z, p), one_minus_w) == v
    assert multiply(unit_power(u, p), one_minus_w) == t_plus_w

    # Write x = s0 X/w, y = -e0 s0 U X/w, r = s0^p R/w^(p-1).
    # With s0^p = p/gamma, the scaled first equation is
    # w^p R^p = (X^p + wR)^p - (X^p + wR - w^p/p)^p.
    x = unit_power(z, -1)
    r = unit_power(v, -1)
    xp = unit_power(x, p)
    a = [value + (r[k - 1] if k else 0) for k, value in enumerate(xp)]
    b = a.copy()
    b[p] -= Fraction(1, p)
    rp = unit_power(r, p)
    assert [left - right for left, right in zip(unit_power(a, p), unit_power(b, p))] == (
        [Fraction(0)] * p + rp[:depth + 1 - p])
    yp = unit_power(multiply(u, x), p)
    assert yp == [value + (2 * r[k - 1] if k else 0) -
                  (Fraction(1, p) if k == p else 0) for k, value in enumerate(xp)]
    for series in (v, z, u, x, r):
        for k, value in enumerate(series):
            assert p ** (4 * k) % value.denominator == 0


def check_auxiliary_dimensions(p, t):
    d = p * p
    for di in (1, p - 1, p, p * (p - 1)):
        b = max(p * (p - 1), 1 + ((d - di) * t + d * (p * (p - 1) // 2 - 1)) // di)
        cols = d * (b + 1 - p * (p - 1) // 2)
        assert (d - di) * (b + t) < cols
        assert di * (t + b) <= d * (t + 2 * p * p)
        assert b + t + 2 <= p ** 5 * (t + 1)


if __name__ == "__main__":
    for prime in (5, 7, 11, 13, 17):
        check_parameter(prime)
    for prime in (5, 7, 13, 37, 257, 10007):
        for t in (1, prime, 10 ** 3, 2 ** (prime // 8)):
            check_auxiliary_dimensions(prime, t)
    p = 10000
    assert (8 * p ** 2) ** 40 < 2 ** p
    assert (80 * p ** 41) ** 20 * 2 ** (27 * p) < 5 ** (20 * p)
    print("Five rational series checks, 96 dimension checks, two exact threshold comparisons passed.")
