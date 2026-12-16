"""Check the cusp logarithms and the Artin digits using finite local rings."""

from fractions import Fraction
from functools import lru_cache

from sympy import Matrix, primerange


def valuation(n, p):
    assert n
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def triples(p, b):
    return {k: tuple(k*x % p for x in b) for k in range(1, p)
            if sum(k*x % p for x in b) == p}


def fraction_mod(q, modulus):
    return q.numerator * pow(q.denominator, -1, modulus) % modulus


def cusp_matrix(p, b, w, prec=18):
    # An actual solution on the 2-adic disk, lifted independently of (2).
    modulus = 2**(prec+12)
    odd = 1
    for digit in range(1, prec+12):
        if (odd**p+1+w**p) % (2**(digit+1)):
            odd += 2**digit
    assert (odd**p+1+w**p) % modulus == 0
    other = w*pow(odd, -1, modulus) % modulus

    @lru_cache(None)
    def integral(d, side, parameter):
        total = Fraction(0)
        alpha = Fraction(side-p, p)
        coef = Fraction(1)
        j = 0
        # Beyond the cutoff, n*v2(parameter)-floor(log2 n) >= prec+12.
        while d+j*p < 2*(prec+12):
            n = d+j*p
            total += coef*Fraction(parameter**n, n)
            j += 1
            coef *= (alpha-j+1)/j
        return fraction_mod((-1 if (side-p) % 2 else 1)*total, modulus)

    rows = {}
    for k, triple in triples(p, b).items():
        row = []
        for i, d in enumerate(triple):
            side = triple[(i+1) % 3]
            first, second = [integral(d, side, u) for u in (w, other)]
            for numerator, denominator, expected in [
                    (first-second, 2*w, d == 1), (first+second, w*w, d == 2)]:
                entry = fraction_mod(Fraction(numerator, denominator), 2**prec)
                assert entry % 2 == expected
                row.append(entry)
        rows[k] = row
    return rows


def compare_cusp_minors():
    for p in primerange(11, 301):
        for n in range(1, p-1):
            b = (1, n, -1-n)
            rows = set(triples(p, b))
            labels = {(d*pow(i, -1, p)) % p for i in b for d in (1, 2)} & rows
            different = len({i % p for i in b}) == 3
            assert len(labels) in ((5, 6) if different else (3,))
        assert len(triples(p, (1, 2, -3))) == (p-1)//2

    for p in (11, 13, 17, 19, 37, 59):
        for w in (2, 4, 6, 8):
            rows = cusp_matrix(p, (1, 2, -3), w)
            b = (1, 2, -3)
            pivots = sorted({d*pow(i, -1, p) % p for i in b for d in (1, 2)})
            assert len(pivots) == 5
            five = Matrix([rows[i][1:] for i in pivots])
            assert int(five.det()) % 2
            if p >= 13:
                assert 3 not in pivots
                det = int(Matrix([rows[i] for i in pivots+[3]]).det())
                assert valuation(det, 2) == 2*valuation(w, 2)
            cusp_matrix(p, (1, 1, -2), w)


def projected_log(p, precision, weight, delta):
    """Log(1+delta) in the group ring, then E_weight divided by E_weight(xi)."""
    bound = p**precision
    working = bound*p**3
    assert all(v % p == 0 for v in delta.values())
    teich = [0]+[pow(i, p**(precision-1), bound) for i in range(1, p)]
    values = [0]+[pow(a, weight, bound) for a in teich[1:]]
    power = [1]+[0]*(p-1)
    result = 0
    for n in range(1, 2*precision+4):
        power = [sum(a*power[(i-j) % p] for j, a in delta.items()) % working
                 for i in range(p)]
        vp = valuation(n, p)
        assert vp <= 3
        value = sum(v*c for v, c in zip(values, power)) % working
        result += (-1)**(n-1)*(value//p**vp)*pow(n//p**vp, -1, bound)
    return result % bound


def residual_digits(p, h):
    l = p**h
    z = l**p
    n = (p+1)*h+2
    modulus = p**(n+3)
    v = -(1+z//p)
    assert (pow(v, p, modulus)+1+z) % modulus == 0
    u = v*l % modulus
    for t in (-1, -3, -5):
        def log(data):
            return projected_log(p, n, t, data)
        anchor = log({-1: -u})
        digits = []
        for shift in (p, -p):
            ratio = u*pow(v, shift, modulus) % modulus
            digits.append(log({-1: ratio, -2: ratio**2})-anchor)
        root_difference = log({1: l})-log({-1: l*pow(v, -1, modulus)})
        for digit in digits:
            assert (digit//p**(2*h) - pow(-2, t, p)*(u//p**h)**2) % p == 0
            assert valuation(digit, p) == 2*h
            assert valuation(digit-root_difference, p) == 3*h
            assert ((digit-root_difference)//p**(3*h)-pow(3, t, p)) % p == 0
        assert (digits[0]-digits[1]-2*u*z) % p**((p+1)*h+1) == 0
        assert valuation(digits[0]-digits[1], p) == (p+1)*h


def ray_rows():
    from itertools import product
    for p in [11, 13, 17, 37]:
        marked = [(1,j) for j in range(p)]+[(0,1)]
        six = [(1,0),(0,1),(1,-1),(1,1),(1,-2),(-2,1)]
        for k in (1, 3, 5):
            def direct(m, n):
                return sum(((i+3)**2 + 5*j**3)*pow(m*i+n*j, k, p)
                           for i,j in marked) % p
            def row(m, n):
                return [m**(k-j)*n**j % p for j in range(k+1)]
            basis = Matrix([row(*f) for f in six[:k+1]])
            coef = basis.inv_mod(p)*Matrix([direct(*f) for f in six[:k+1]])
            for m,n in product(range(p), repeat=2):
                assert (sum(a*b for a,b in zip(row(m,n),coef))-direct(m,n)) % p == 0


if __name__ == "__main__":
    compare_cusp_minors()
    ray_rows()
    for p in (11, 13, 17, 37):
        for h in (1, 2, 3):
            residual_digits(p, h)
    print("Cusp matrices, exceptional minors, three ray interpolations, and all three Artin depths passed.")
