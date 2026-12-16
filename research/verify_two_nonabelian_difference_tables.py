"""Local coordinates, marks, signs, and group-ring checks for the two difference tables."""

from math import comb

from sympy import factorint, primerange, primitive_root


def index(value, zeta, p, q):
    residue = pow(value % q, (q - 1) // p, q)
    return next(j for j in range(p) if pow(zeta, j, q) == residue)


def check_marks(p, bound):
    outer = inner = ordinary = 0
    for q in primerange(p + 1, bound):
        if (q - 1) % p:
            continue
        zeta = pow(int(primitive_root(q)), (q - 1) // p, q)
        roots = {pow(i, p, q): i for i in range(1, q)}
        if 2 not in roots:
            continue
        for k in range(p):
            alpha = roots[2] * pow(zeta, k, q) % q
            a = pow(1 + zeta, -1, q)
            b, c = a * zeta % q, -a * alpha % q
            if (b + c) % q in roots and (c + a) % q in roots:
                x, y, z = roots[(b + c) % q], roots[(c + a) % q], 1
                assert (pow(a, p, q) + pow(b, p, q) + pow(c, p, q)) % q == 0
                gamma = y * pow(x, -1, q) % q
                assert pow(gamma, p, q) == (1 - alpha) * pow(zeta - alpha, -1, q) % q
                for j in range(p):
                    zj = pow(zeta, j, q)
                    assert (x - zj * y) % q == x * (1 - zj * gamma) % q
                outer += 1
            a = b = pow(2, -1, q)
            c = -a * alpha % q
            if (a + c) % q not in roots:
                continue
            x, z = roots[(a + c) % q], 1
            eta = x
            for inner_mark in (1, zeta):
                y = inner_mark * x % q
                assert (pow(y, p, q) - a - c) % q == 0
                assert (pow(eta, p, q) - (1 - alpha) * pow(2, -1, q)) % q == 0
                assert pow(z * pow(-c * pow(a, -1, q), -1, q) % q, p, q) == a
                if inner_mark == 1:
                    ordinary += 1
                    continue
                for j in range(p):
                    zj = pow(zeta, j, q)
                    ej = (1 - eta * zj) % q
                    assert (z - zj * x) % q == z * ej % q
                    old = index(1 - eta * pow(zeta, 1 - j, q), zeta, p, q)
                    swapped = index(1 - (y * pow(z, -1, q)) * pow(zeta, -j, q),
                                    pow(zeta, -1, q), p, q)
                    assert (old + swapped) % p == 0
                inner += 1
        if min(outer, inner, ordinary) >= 10:
            break
    return outer, inner, ordinary


def check_wild_congruences():
    count = 0
    for p in primerange(5, 200):
        modulus = p * p
        lifts = {t: pow(t, p, modulus) for t in range(1, p)}
        for r in range(1, p - 1):
            a, b, c = lifts[1], lifts[r], lifts[p - 1 - r]
            if (a + b + c) % modulus:
                continue
            x, y, z = (lifts[(-n) % p] for n in (a, b, c))
            for root, coordinate, square_sum in ((x, a, b + c), (y, b, c + a), (z, c, a + b)):
                assert (root + coordinate) % modulus == 0
                assert (pow(root, p, modulus) - square_sum) % modulus == 0
            count += 1
        assert all(comb(p - 1, s) * (-1) ** (p - 1 - s) % p == 1 for s in range(p))
    return count


def check_cyclotomic_corrections():
    def angular(value, q):
        order = 0
        assert value != 0
        while value % q == 0:
            value //= q
            order += 1
        return order, value % q

    count = 0
    for p in (5, 7, 11):
        for a, b in ((1, 2), (2, 3), (-2, 1), (3, 4)):
            phi = (b**p - a**p) // (b - a)
            for q, weight in factorint(phi).items():
                if q == p:
                    continue
                z = b * pow(a, -1, q) % q
                modulus = q ** (weight + 1)
                lifted = z
                for _ in range(weight):
                    lifted = (lifted - (pow(lifted, p, modulus) - 1)
                              * pow(p * pow(lifted, p - 1, modulus), -1, modulus)) % modulus
                assert pow(lifted, p, modulus) == 1
                for s in range(1, p):
                    tame_sum = 0
                    for t in range(1, p):
                        local = pow(lifted, t, modulus)
                        order_d, unit_d = angular(b - a * local, q)
                        order_ds, unit_ds = angular(a - b * pow(local, s, modulus), q)
                        unit_t = (1 - local) * pow(unit_d, -1, q) % q
                        tame_sum -= order_d * index(unit_ds, local % q, p, q)
                        tame_sum -= order_ds * index(unit_t, local % q, p, q)
                    if s == p - 1:
                        xi = (1 - z) * pow(z, -1, q) % q
                    else:
                        k = (-s) % p
                        zk = pow(z, pow(k, -1, p), q)
                        correction = (1 - zk) * pow(z - zk, -1, q) % q
                        xi = (1 - pow(z, s + 1, q)) * pow(correction, k, q) % q
                        xi = xi * pow(a, 1 - k, q) % q
                    assert (tame_sum + weight * index(xi, z, p, q)) % p == 0
                    count += 1
    return count


if __name__ == "__main__":
    for exponent in (5, 7, 11):
        counts = check_marks(exponent, 5000)
        assert min(counts) > 0
        print(f"p={exponent}: outer, inner, remaining ordinary marks = {counts}")
    print("Wild Teichmüller triples tested:", check_wild_congruences())
    print("Circular corrections checked by lifting all local primes:", check_cyclotomic_corrections())
