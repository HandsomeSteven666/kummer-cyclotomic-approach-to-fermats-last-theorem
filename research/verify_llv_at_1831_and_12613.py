"""Direct full-spectrum Lehmer–Lehmer–Vandiver certificates at two exponents."""

from math import isqrt

import numpy as np


def prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n) + 1))


def irregular_indices(p):
    modulus = p*p
    assert modulus**2 < 2**63 and modulus*p < 2**63
    residues = np.arange(1, p, dtype=np.int64)
    squares = (residues * residues) % modulus
    powers = np.ones(p-1, dtype=np.int64)
    indices = []
    for k in range(2, p-1, 2):
        powers = powers * squares % modulus
        total = int(powers.sum()) % modulus
        assert total % p == 0
        if total == 0:
            indices.append(k)
    return indices


def certificate(p, q, k):
    e = (q-1)//p
    w = pow(2, e//2, q)
    sine = johnson = 1
    correction = 0
    for j in range(1, (p+1)//2):
        exponent = pow(j, p-1-k, q-1)
        first = pow(w, j, q) - pow(w, -j, q)
        second = pow(2, e*j, q) - 1
        sine = sine * pow(first, exponent, q) % q
        johnson = johnson * pow(second, exponent, q) % q
        correction = (correction + j*exponent) % (q-1)
    assert sine == johnson * pow(2, -(e//2)*correction, q) % q
    return sine, pow(sine, e, q)


if __name__ == "__main__":
    for p, expected in ((1831, [1274]), (12613, [308, 502, 9400, 10536])):
        assert prime(p)
        indices = irregular_indices(p)
        assert indices == expected
        for e in range(2, p-1, 2):
            q = e*p + 1
            if not prime(q) or pow(2, e, q) == 1:
                continue
            table = [(k, *certificate(p, q, k)) for k in indices]
            if all(value != 1 for _, _, value in table):
                assert q < p*p - p
                print(f"p={p}, q={q}, e={e}, t^e={pow(2, e, q)}, "
                      f"w={pow(2, e//2, q)}, rows={table}")
                break
        else:
            raise AssertionError("No common auxiliary prime found")
