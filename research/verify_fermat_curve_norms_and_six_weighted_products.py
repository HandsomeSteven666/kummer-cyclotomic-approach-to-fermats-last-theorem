"""Exact identities and finite-field checks on local Fermat points."""
from collections import Counter
from functools import cache

from sympy import Poly, discriminant, expand, gcd, primerange, primitive_root, resultant, symbols


def homogeneous(index, numerator, denominator):
    if index == 2:
        return numerator + denominator
    return numerator**2 + numerator * denominator + denominator**2


def verify_polynomials():
    u = symbols("u")
    v = -1 - u
    t = u * v
    q = t**2 + 3 * t + 5
    h_numerator = (1 - t) * q
    assert expand(6 - (1+t) * (1+t+t**2) - h_numerator) == 0
    defining = [homogeneous(index, v, u**2) for index in (2, 3)]
    assert discriminant(defining[1], u) == 189
    assert expand(defining[1]).subs(u, 0) == expand(defining[1]).subs(u, -1) == 1
    assert Poly(h_numerator - 2*u**2*(2*u+7), u).rem(Poly(defining[0], u)).is_zero
    assert resultant(defining[0], 2*u+7, u) == 59
    assert gcd(Poly(defining[1], u, modulus=2), Poly(h_numerator, u, modulus=2)).is_one
    for numerator, denominator in [(t, 1), (u, v**2)]:
        table = [
            [abs(resultant(poly, homogeneous(index, numerator, denominator), u))
             for index in (2, 3)] for poly in defining
        ]
        assert table == [[4, 19], [19, 243]]
    assert resultant(q, 1+t, u) == 9
    alpha = u**2+3*u+5
    assert resultant(alpha, 1+u, u) == 3
    assert resultant(alpha, u, u) == 5
    x, z = symbols("x z")
    axis_cubic = x**3-z*(x-1)**2
    two = resultant(axis_cubic, 2-x, x)
    three = resultant(axis_cubic, x**2-3*x+3, x)
    assert expand(two-(8-z)) == 0
    assert expand(three-(z**2-9*z+27)) == 0
    assert expand(216-two*three-z*(z**2-17*z+99)) == 0


def verify_at_prime(p, prime):
    generator = int(primitive_root(prime))
    power = (prime - 1) // p
    zeta = pow(generator, power, prime)
    roots = [pow(zeta, j, prime) for j in range(p)]
    phases = {value: j for j, value in enumerate(roots)}
    # Use every pair of pth-power coordinate values and two root choices.
    coordinate = {}
    for x in range(1, prime):
        coordinate.setdefault(pow(x, p, prime), x)

    @cache
    def moment(t, s):
        value = 1
        for j, root in enumerate(roots):
            factor = homogeneous(s, t * root % prime, 1) % prime
            value = value * pow(factor, j, prime) % prime
        return value

    counts = Counter()
    for u, x in coordinate.items():
        v = (-1 - u) % prime
        if v not in coordinate:
            continue
        y0 = coordinate[v]
        for y in (y0, y0 * zeta % prime):
            counts["coordinate triples"] += 1
            axes = [x*y % prime, y*pow(x, -2, prime) % prime, x*pow(y, -2, prime) % prime]
            assert axes[0] * axes[1] * axes[2] % prime == 1
            ts = [pow(t, p, prime) for t in axes]
            norm_v = (1-u*v) % prime
            active = []
            for s in (2, 3):
                for i, t in enumerate(axes):
                    target = ts[i]
                    if homogeneous(s, target, 1) % prime:
                        continue
                    order_is_primitive = pow(t, s, prime) != 1
                    if order_is_primitive:
                        active.append((s, i))
                        coord = (1, x, y)[i]
                        assert (1-target)*pow(coord, 2*p, prime) % prime == norm_v
                        exponent = 1 if s == 2 else 2
                        assert pow(norm_v, exponent*power, prime) == pow(s, power, prime)
                        counts[f"primitive order {s}p"] += 1
                if norm_v == 0:
                    product = 1
                    for t in axes:
                        observed = pow(moment(t, s), power, prime)
                        expected = pow(pow(s, power, prime), -phases[t], prime)
                        assert observed == expected
                        product = product * observed % prime
                    assert product == 1
                    counts["source products"] += 1
            assert len(active) <= 1
    return counts


if __name__ == "__main__":
    verify_polynomials()
    counts = Counter()
    for p in (5, 7, 11):
        for prime in primerange(5, 1400):
            if (prime - 1) % p == 0:
                counts.update(verify_at_prime(p, int(prime)))
    assert all(counts[key] > 0 for key in ["source products", "primitive order 2p", "primitive order 3p"])
    print("Exact resultants and valuations verified.", dict(counts))
