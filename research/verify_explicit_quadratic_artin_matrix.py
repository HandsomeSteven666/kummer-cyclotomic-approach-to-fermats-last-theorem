"""Independent local and integer checks for the explicit Artin matrix."""
from math import gcd

from sympy import jacobi_symbol, primerange


def strip(n, prime):
    assert n
    exponent = 0
    while n % prime == 0:
        exponent += 1
        n //= prime
    return exponent, n


def jac(a, m):
    assert m > 0 and m % 2
    return int(jacobi_symbol(a, m))


def hilbert(a, b, place):
    if place == "real":
        return -1 if a < 0 and b < 0 else 1
    e, u = strip(a, place)
    f, v = strip(b, place)
    if place == 2:
        exponent = ((u - 1) // 2) * ((v - 1) // 2)
        exponent += e * ((v * v - 1) // 8) + f * ((u * u - 1) // 8)
        return (-1) ** (exponent % 2)
    return ((-1) ** ((e * f * ((place - 1) // 2)) % 2)
            * jac(u, place) ** f * jac(v, place) ** e)


def local_product(t, s, p, place):
    F, D = 2 * t ** p + s ** p, t - s
    Q = t * t + t * s + s * s
    G = t * D * Q
    L = 2 * t + s if p % 3 == 1 else D
    product = 1
    for a, b in ((F, G), (t, D), (Q, L), (t, -1), (3, D * L)):
        product *= hilbert(a, b, place)
    return product


def generic_reciprocity():
    count = 0
    for p in (11, 13, 17, 19, 23, 37):
        for t in range(-15, 16):
            for s in range(-15, 16):
                if not t * s or gcd(t, s) != 1 or s in (t, -2 * t):
                    continue
                F = 2 * t ** p + s ** p
                h, odd_part = strip(strip(abs(F), 2)[1], 3)
                G = t * (t ** 3 - s ** 3)
                assert gcd(G, odd_part) == 1
                at2, at3, real = (local_product(t, s, p, w)
                                 for w in (2, 3, "real"))
                assert at2 * at3 * real == jac(G, odd_part)
                assert jac(p, 3) ** h * at3 == -jac(p, 3)
                # At 2 the condition depends on the position of the even entry.
                if (t % 4 == 0 or s % 4 == 0
                        or (t % 2 and s % 2 and (t + s) % 8 == 0)):
                    assert at2 == -jac(p, 3)
                count += 1
    return count


def lift_unit(x, power, target, prime, precision):
    """Simple-root Newton lift to the requested prime power."""
    modulus = prime ** precision
    assert (x ** power - target) % prime == 0
    for _ in range(precision.bit_length()):
        x = (x - (pow(x, power, modulus) - target)
             * pow(power * pow(x, power - 1, modulus), -1, modulus)) % modulus
    assert pow(x, power, modulus) == target % modulus
    return x


def local_fermat_samples():
    count = 0
    split = 0
    common = 0
    for p in (11, 13, 17, 19, 23, 37):
        for ell in primerange(3, 230):
            if ell == p:
                continue
            zs = [z for z in range(1, ell) if pow(z, p, ell) == 2]
            rs = [r for r in range(1, ell) if pow(r, p, ell) == 1]
            for r in rs:
                r0 = pow(r, (p + 1) // 2, ell)
                for z in zs:
                    for e in (1, 2):
                        precision = 2 * e + 7
                        modulus = ell ** precision
                        u = lift_unit(r, p, 1, ell, precision) + ell ** e
                        s = lift_unit(-z, p, -1 - pow(u, p, modulus),
                                      ell, precision)
                        alpha = lift_unit(z * pow(r0, -1, ell), p, 2,
                                          ell, precision)
                        assert strip(u ** p - 1, ell)[0] == e
                        beta = (s * s - alpha * alpha * u) % modulus
                        order, unit = strip(beta, ell)
                        assert order == 2 * e and jac(unit, ell) == jac(p, ell)
                        for t, other in ((u, 1), (1, u)):
                            val = (t * t - alpha * alpha * other * s) % modulus
                            if ell == 3:
                                # Here each of the three linear primes coincides.
                                # A deeper collision can require more precision.
                                if val:
                                    v, unit = strip(val, ell)
                                    assert v % 2 == 0 and jac(unit, ell) == jac(p, ell)
                                    common += 1
                            else:
                                assert jac(val, ell) == jac(t * (t ** 3 - s ** 3), ell)
                        count += 1
                        split += int(r != 1)
    # A split prime with both z^p=2 and nontrivial r^p=1 need not be small.
    p = 11
    # Search modest prime moduli until a completely split prime is found.
    for ell in primerange(2 * p + 1, 15000):
        if ell % p != 1 or pow(2, (ell - 1) // p, ell) != 1:
            continue
        zs = [z for z in range(1, ell) if pow(z, p, ell) == 2]
        rs = [r for r in range(2, ell) if pow(r, p, ell) == 1]
        for r in rs:
            for z in zs:
                alpha = z * pow(pow(r, (p + 1) // 2, ell), -1, ell) % ell
                assert pow(alpha, p, ell) == 2 and alpha * alpha * r % ell == z * z % ell
                for t, other in ((r, 1), (1, r)):
                    assert jac(t * t + alpha * alpha * other * z, ell) == jac(t * (t ** 3 + z ** 3), ell)
                split += 1
        break
    assert split and common
    return count, split, common


def residue_fields():
    """Polynomial arithmetic modulo Phi_p; all irreducible factors have degree f."""
    count = 0
    for p in (11, 13, 17):
        for ell in primerange(3, 51):
            if ell == p:
                continue
            f = next(i for i in range(1, p) if pow(ell, i, p) == 1)

            def mul(a, b):
                c = [0] * p
                for i, ai in enumerate(a):
                    for j, bj in enumerate(b):
                        c[(i + j) % p] += ai * bj
                return [(x - c[-1]) % ell for x in c[:-1]]

            def character(a):
                n = (ell ** f - 1) // 2
                y = [1] + [0] * (p - 2)
                while n:
                    if n % 2:
                        y = mul(y, a)
                    a = mul(a, a)
                    n //= 2
                return y

            # 1-X and 1-X^{-1} represent opposite primitive-root indices.
            a = [1, -1] + [0] * (p - 3)
            b = [2] + [1] * (p - 2)
            x, y = character(a), character(b)
            if f % 2 == 0:
                sign = (-1) ** (((ell ** (f // 2) + 1) // 2) % 2)
                assert x == [sign % ell] + [0] * (p - 2)
            else:
                assert mul(x, y) == [jac(-1, ell) % ell] + [0] * (p - 2)
            count += 1
    return count


def diagonals():
    count = 0
    for p in (11, 13, 17, 19, 23, 37):
        for u in range(-12, 13):
            for v in range(-12, 13):
                if not u * v or gcd(u, v) != 1 or (u - v) % p == 0:
                    continue
                if u % 2 and v % 2 and (u + v) % 8:
                    continue
                if u % 4 == 2 or v % 4 == 2:
                    continue
                N, d = u ** p - v ** p, u - v
                e, odd = strip(d, 2)
                star = odd if odd % 4 == 1 else -odd
                assert e == strip(N, 2)[0]
                assert jac(p, abs(N) >> e) == jac(star, p)
                count += 1
    return count


def relative_pairings_and_endpoints():
    from sympy import primitive_root

    count = 0
    for p in (11, 13, 17, 19, 37, 73):
        g = int(primitive_root(p))
        for d in range(1, p):
            if (p - 1) % d:
                continue
            h = (p - 1) // d
            orbits = [{pow(g, j + d * a, p) for a in range(h)}
                      for j in range(d)]
            assert len(set.union(*orbits)) == p - 1
            rows = []
            for i, orbit in enumerate(orbits):
                j = min(orbit)
                row = [sum(j != x for x in other) % 2 for other in orbits]
                assert row == [int(k == i) ^ (h % 2) for k in range(d)]
                rows.append(sum(bit << k for k, bit in enumerate(row)))
            # In F2 both I and I + J (where d is even) are involutions.
            for i, row in enumerate(rows):
                product = 0
                for k, other in enumerate(rows):
                    if (row >> k) & 1:
                        product ^= other
                assert product == 1 << i
            count += 1

    p = 11
    ell = next(q for q in primerange(23, 15000)
               if q % p == 1 and pow(2, (q - 1) // p, q) == 1)
    zs = [z for z in range(1, ell) if pow(z, p, ell) == 2]
    endpoints = 0
    for r in [x for x in range(2, ell) if pow(x, p, ell) == 1]:
        for z in zs:
            root = z * pow(pow(r, (p + 1) // 2, ell), -1, ell) % ell
            left, right = z * pow(r, -1, ell) % ell, z
            assert len({left, root, right}) == 3
            for end, value in ((left, 1 - pow(r, -1, ell)), (right, 1 - r)):
                assert pow(end, p, ell) == 2
                assert jac(z * z - end * end * r, ell) == jac(value, ell)
                endpoints += 1
    return count, endpoints


if __name__ == "__main__":
    print("Generic reciprocity and local 3-adic identities:", generic_reciprocity())
    print("Local point lifts, split directions, common-prime readings:", local_fermat_samples())
    print("Cyclotomic residue algebras:", residue_fields())
    print("Signed diagonal reciprocity:", diagonals())
    print("Intermediate-field matrices and primitive endpoints:", relative_pairings_and_endpoints())
