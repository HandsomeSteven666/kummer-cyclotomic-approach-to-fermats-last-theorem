"""Integer certificate for the 39-digit six-point example (no dependencies)."""
from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod


P = 195566187882535253346617788843671155873
T = 56995580458815456364667037396524102560
D = 544
Q = (577, 1327, 271)

# Factored p-1 and a witness of order p-1, applied recursively.
CERT = {
    P: (3, {2:5, 17:1, 13457:1, 3135788323:1, 8519220902334245878583:1}),
    8519220902334245878583: (5, {2:1, 4259610451167122939291:1}),
    4259610451167122939291: (2, {2:1, 5:1, 13:2, 47:1, 509:1, 3085609:1, 34144963:1}),
    34144963: (2, {2:1, 3:1, 5690827:1}),
    5690827: (22, {2:1, 3:2, 409:1, 773:1}),
    3085609: (11, {2:3, 3:1, 83:1, 1549:1}),
    3135788323: (3, {2:1, 3:1, 31:1, 41:1, 411197:1}),
    411197: (2, {2:2, 17:1, 6047:1}),
    13457: (3, {2:4, 29:2}),
}


def prime(r):
    if r < 10000:
        assert r >= 2 and all(r % a for a in range(2, isqrt(r)+1))
        return
    w, factors = CERT[r]
    assert prod(a**e for a, e in factors.items()) == r-1
    assert pow(w, r-1, r) == 1
    for a in factors:
        prime(a)
        assert gcd(pow(w, (r-1)//a, r)-1, r) == 1


def main():
    for r in (P, 3, *Q):
        prime(r)
    K, n = prod(Q), 3*prod(Q)
    assert (K, n) == (207499009, 622497027) and 2*n < P
    assert gcd(n, D) == 1 and P % D == 1 and D == 2**5*17
    assert pow(T, D, P) == 1 and all(pow(T, D//a, P) != 1 for a in (2,17))
    assert pow(T, 5, P) == T-1
    X = pow(T, -pow(n, -1, D), P)
    w = (1-T) % P
    points = {T, w, pow(T,-1,P), pow(w,-1,P), -T*pow(w,-1,P)%P, -w*pow(T,-1,P)%P}
    A = {1,543,4,540,267,277}
    assert points == {pow(T,e,P) for e in A}
    assert len(points | {T*z%P for z in points}) == 12
    assert all(q % 3 == 1 for q in Q)
    coefficients = Counter({1:1})
    for q in Q:
        for a, c in list(coefficients.items()):
            coefficients[a*q % D] -= c
    assert all(c == 0 for c in coefficients.values())
    available, detecting = [], []
    for size in range(1, 5):
        for subset in combinations((3,*Q), size):
            r = prod(subset)
            if pow(r,-1,D) in A:
                available.append(r)
                if (n//r) % 3 == 0:
                    detecting.append(r)
    assert detecting == [K] and not set(available).intersection((3,*Q))
    value = X*prod(q-1 for q in Q) % P
    assert value == 193992123412998106751631774294251265602
    qp = (pow(2,P-1,P*P)-1)//P
    assert qp == 26623497519653429651239969216420377186
    print('Prime and order certified; 12 distinct nodes; all Euler coefficients zero.')
    print('Available ratios', available, 'detecting ratios', detecting, 'nonzero read', value)


if __name__ == '__main__':
    main()
