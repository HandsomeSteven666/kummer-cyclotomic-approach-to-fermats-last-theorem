"""Check the deck commutator in actual residue fields and the normalized two-axis phase."""

from itertools import permutations
from math import isqrt


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def verify_deck(p):
    for q in range(2 * p * p + 1, 100 * p * p, 2 * p):
        if not prime(q):
            continue
        zeta = next(t for x in range(2, q) if (t := pow(x, (q - 1) // p, q)) != 1)
        powers = {pow(t, p, q): t for t in range(1, q)}
        for x in range(2, q):
            y = powers.get((1 - pow(x, p, q)) % q)
            if not y:
                continue
            def product(t):
                result = 1
                for i in range(1, p):
                    result = result * pow(1 - pow(zeta, i, q) * t, i, q) % q
                return result
            z = powers.get(product(x))
            if not z:
                continue
            def alpha(point):
                x, y, z = point
                return zeta * x % q, y, (1 - x) * z * pow(y, -1, q) % q
            def beta(point):
                x, y, z = point
                return x, zeta * y % q, z
            ab = alpha(beta((x, y, z)))
            ba = beta(alpha((x, y, z)))
            assert ab[:2] == ba[:2] and zeta * ab[2] % q == ba[2]
            for X, Y, Z in (ab, ba):
                assert (pow(X, p, q) + pow(Y, p, q)) % q == 1
                assert pow(Z, p, q) == product(X)
            return q
    raise AssertionError(f"No geometric test point for p={p}")


def verify_axis(p, weights):
    coeff = {}
    for t in weights:
        r, s = (x for x in weights if x != t)
        coeff[t] = r * s * pow((t-r)*(t-s), -1, p) % p
    determinant = -(weights[0]-weights[1])*(weights[0]-weights[2])*(weights[1]-weights[2])
    determinant *= pow(weights[0]*weights[1]*weights[2], -1, p)
    half = pow(2, -1, p)
    for axis in (0, 1):
        for d, j in ((1, 0), (2, 3 % p), (p-2, 1)):
            total = [0, 0]
            missing = [0, 0]
            for perm in permutations(range(3)):
                sign = (-1) ** sum(a > b for k, a in enumerate(perm) for b in perm[k+1:])
                exponent = [weights[perm.index(k)] for k in range(3)]
                n = -sign * pow(exponent[axis], -1, p)
                m = exponent[(axis + 1) % 3]
                # beta raises the first coordinate by n and shears the second by m.
                t, z = 0, 0
                for _ in range(d):
                    z = (z + m*t + m*n*half) % p
                    t = (t + n) % p
                # The commutator fixes the center translation in this basis.
                z = (z - exponent[axis]*n*j) % p
                for h, value in enumerate((t, z)):
                    total[h] += value
                    missing[h] += sign * coeff[exponent[2]] * value
            assert total[0] % p == missing[0] % p == 0
            assert total[1] % p == d*d*determinant*half % p
            theta = missing[1] * pow(total[1], -1, p) % p
            assert theta == (4*j*pow(d, -2, p) + 1)*pow(determinant, -1, p) % p


if __name__ == "__main__":
    for p in (7, 11, 13, 17, 37, 43, 67):
        q = verify_deck(p)
        count = 0
        for s in range(1, p-1):
            weights = (1, s, (-1-s) % p)
            if len(set(weights)) == 3 and (1+s+s*s) % p:
                verify_axis(p, weights)
                count += 1
        print(f"p={p}, residue characteristic={q}, ordinary parameters={count}")
