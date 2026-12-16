"""Finite-field certificates for reduction of the four distinct common roots."""

from math import gcd

from flint import nmod_mat


def representatives(n):
    return [s for s in range(1, n) if gcd(s, n) == 1]


def signed_corank(n, prime):
    units = representatives(n)
    rows = []
    for b in units:
        inverse = pow(b, -1, n)
        indices = [j * inverse % n for j in units]
        for degree in (0, 1):
            rows.append([(-1)**s * s**degree % prime for s in indices])
    return len(units) - nmod_mat(rows, prime).rank()


def cubic_coranks(n, prime, eta):
    assert eta != 1 and pow(eta, 3, prime) == 1
    xi = pow(eta, pow(n, -1, 3), prime)
    units = representatives(n)
    simple, derivatives = [], []
    for b in units:
        inverse = pow(b, -1, n)
        indices = [j * inverse % n for j in units]
        for residue in range(3):
            simple.append([int(s % 3 == residue) for s in indices])
        z = pow(xi, b, prime) * eta % prime
        derivatives.append([(s - 1) * pow(z, s - 1, prime) % prime for s in indices])
    return tuple(len(units) - nmod_mat(rows, prime).rank()
                 for rows in (simple, simple + derivatives))


if __name__ == "__main__":
    for prime, m, expected in ((7, 1, 0), (7, 5, 0), (7, 25, 0), (11, 1, 0),
                               (11, 13, 0), (13, 1, 0), (13, 11, 0), (11, 5, 6)):
        actual = signed_corank(m * prime, prime)
        print("signed", prime, m, actual)
        assert actual == expected
    for n, expected7, expected31 in ((55, (3, 0), (3, 0)), (65, (5, 1), (3, 0)),
                                     (77, (1, 0), (2, 0)), (85, (2, 0), (2, 0)),
                                     (110, (5, 0), (5, 0)), (175, (4, 0), (7, 0)),
                                     (275, (3, 0), (3, 0))):
        for prime, eta, expected in ((7, 2, expected7), (31, 5, expected31)):
            actual = cubic_coranks(n, prime, eta)
            conjugate = cubic_coranks(n, prime, pow(eta, -1, prime))
            print("cubic", n, prime, actual, conjugate)
            assert actual == expected
            assert conjugate == expected
