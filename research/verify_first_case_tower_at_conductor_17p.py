"""Check the fixed-conductor unit and weighted tower certificates exactly."""

from fractions import Fraction
from itertools import permutations
from math import factorial, isqrt, prod


def verify():
    q, z, xi = 239, 211, 24
    assert all(q % a for a in range(2, isqrt(q) + 1))
    assert pow(z, 17, q) == pow(xi, 7, q) == 1 and z != 1 and xi != 1
    logs = {pow(xi, i, q): i for i in range(7)}

    def w(i):
        return (1 - pow(z, i, q)) * (1 - pow(z, -i, q)) % q

    matrix = [
        [logs[pow(w(a*b) * pow(w(b), -1, q), 34, q)] for a in range(2, 9)]
        for b in range(1, 8)
    ]
    assert matrix == [
        [3, 0, 0, 5, 6, 5, 0], [4, 3, 4, 2, 2, 4, 4],
        [6, 0, 5, 3, 0, 0, 5], [0, 5, 0, 0, 5, 6, 3],
        [0, 5, 2, 2, 2, 2, 1], [6, 1, 6, 1, 4, 1, 1],
        [2, 2, 1, 2, 2, 5, 0],
    ]
    determinant = 0
    for cols in permutations(range(7)):
        inversions = sum(cols[i] > cols[j] for i in range(7) for j in range(i + 1, 7))
        determinant += (-1)**inversions * prod(matrix[i][cols[i]] for i in range(7))
    assert determinant % 7 == 2

    # Taylor bounds for log(phi)>2/5 and log(17/2)<5/2.
    a, b = Fraction(2, 5), Fraction(5, 2)
    tail = a**3 / factorial(3) / (1 - a/4)
    assert sum(a**j / factorial(j) for j in range(3)) + tail < Fraction(3, 2)
    assert sum(b**j / factorial(j) for j in range(4)) > Fraction(17, 2)
    index_bound = (1 + Fraction(2 * 35, 1) / a)**7
    assert index_bound == 176**7 == 5231047633534976 < 6700000000000000
    assert [(pow(3, p-1, p*p)-1)//p for p in (1093, 3511)] == [312, 7]

    x = Fraction(1, 4)
    ordinary = 1 - 7*x + 8*x*x/(1-x)
    assert ordinary == Fraction(-1, 12)
    marked_at_five = ordinary + 16*x**5 + Fraction(1, 24)
    assert marked_at_five == -Fraction(5, 192)
    for p in (5, 7, 11, 17, 23, 101):
        split_places = 4**(p-1)//24
        multiplicities = {j: 8 for j in range(1, p)}
        multiplicities[1], multiplicities[p-1] = 9, 7
        actual = (1 - 7*(x-x**p) + 9*x**p
                  + sum(multiplicities[j] * x**j for j in range(2, p))
                  + split_places*x**(p-1))
        assert actual < -Fraction(1, 24) + 16*x**p <= marked_at_five < 0
    print(f"unit determinant mod 7 = {determinant % 7}; saturation index <= {index_bound}")
    print(f"marked weighted bound at p=5 is <= {marked_at_five}; it decreases for larger p")


if __name__ == "__main__":
    verify()
