"""Exact signed minors of the conductor-12 character filters, over Z[zeta_12,T]."""

from itertools import permutations
from math import comb, factorial

from flint import fmpz_poly


ring_modulus = fmpz_poly([1,0,-1,0,1])
one = fmpz_poly([1])
root = fmpz_poly([0,1])
roots = [root**j % ring_modulus for j in range(12)]
unknown = [1,3,5,7,9,11]


def matrix(t):
    out = []
    for denominator, k, inputs, signs in [
        (3,12,[4,8],[1,-1]), (2,4,[4,8],[1,1]), (2,12,[4,8],[1,1]),
        (2,4,[6],[1]), (2,12,[6],[1]),
    ]:
        parity = 1 if denominator == 3 else -1
        row = [fmpz_poly() for _ in unknown]
        for j in range(k):
            r = 12*j//k
            weight = sum((roots[r*l % 12] + parity*roots[-r*(1+l) % 12]
                          for l in range(k//denominator)), fmpz_poly())
            for pos, power in enumerate(inputs):
                angle = (power+r) % 12
                if angle not in unknown:
                    continue
                other = one if len(inputs) == 1 else one-t*roots[inputs[1-pos]]
                i = unknown.index(angle)
                row[i] += signs[pos]*weight*other % ring_modulus
        out.append(row)
    return out


def minors(t):
    mat = matrix(t)
    signed = []
    for omitted in range(6):
        cols = [i for i in range(6) if i != omitted]
        det = fmpz_poly()
        for perm in permutations(cols):
            term = one
            for i,j in enumerate(perm):
                term = term*mat[i][j] % ring_modulus
            inversions = sum(x > y for i,x in enumerate(perm) for y in perm[i+1:])
            det += (-1)**(omitted+inversions)*term
        signed.append(det)
    return signed


def signed_polynomials():
    values = list(zip(*(minors(t) for t in range(4))))
    polynomials = []
    for ys in values:
        diffs = [sum(((-1)**(j-i)*comb(j,i)*ys[i] for i in range(j+1)), fmpz_poly())
                 for j in range(4)]
        # 1, T, T(T-1)/2, T(T-1)(T-2)/6
        linear = diffs[1]-diffs[2]//2+diffs[3]//3
        quadratic = diffs[2]//2-diffs[3]//2
        polynomials.append([diffs[0], linear, quadratic, diffs[3]//factorial(3)])
    for t in (-2, -1, 4, 7):
        assert [sum((c*t**i for i,c in enumerate(poly)), fmpz_poly())
                for poly in polynomials] == minors(t)
    return polynomials


if __name__ == "__main__":
    factors = [(roots[1], -1), (fmpz_poly(), 0), (roots[11], 1),
               (roots[1], 1), (fmpz_poly(), 0), (roots[11], -1)]
    for idx, coeff, (a,b) in zip(unknown, signed_polynomials(), factors):
        assert coeff == [1536*f for f in [b*one, a-2*b, b-2*a, a]]
        print(f"j={idx}: 1536(T-1)^2 times ({a})T + ({b}) inside the final factor.")
