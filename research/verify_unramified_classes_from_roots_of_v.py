"""Check cyclic module lengths, character counts, and arithmetic examples."""

from itertools import product
from math import comb, factorial, isqrt


def prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n) + 1))


def cyclic_difference(row, p):
    return [(row[j-1] - value) % p for j, value in enumerate(row)]


def module_check(p, n):
    size = p**n
    # Use exact binomial coefficients to compare the weighted product with
    # minus (sigma-1)^(P-2), modulo the constant row (the known relation).
    top = [comb(size-2, j) * (-1)**(size-2-j) % p for j in range(size-1)] + [0]
    assert len({(j+top[j]) % p for j in range(size)}) == 1
    assert cyclic_difference(top, p) == [1]*size
    assert cyclic_difference(list(range(size)), p) == [p-1]*size
    for height in (3, 4, 5):
        k = size - 2*height*(p-1) + 1
        if k < 2:
            continue
        weights = [j % (p-1) for j in range(k, size-1)]
        assert len(weights) == 2*height*(p-1) - 2
        assert weights.count(1) == 2*height - 1
        assert weights[-1] == p-2
        assert 2*height*(p-1)+k == size+1


def select_tame_prime(p):
    for k in range(1, 5000):
        ell = 6*k*p*p+1
        if k % p and prime(ell):
            return ell
    raise AssertionError(p)


def independent_parameter(p, height):
    ell = select_tame_prime(p)
    zeta = next(pow(b, (ell-1)//p, ell) for b in range(2, ell)
                if pow(b, (ell-1)//p, ell) != 1)
    den = p**(2*height)
    num = zeta*den % ell
    while num % p == 0 or (pow(num, p, ell*ell)-pow(den, p, ell*ell)) % (ell*ell) == 0:
        num += ell
    assert num % p != 0 and (pow(num, p, ell)-pow(den, p, ell)) % ell == 0
    return ell, num, den


def finite_fermat_example(p, q, a, b, theta, zeta):
    assert prime(q) and (q-1) % p == 0 and (q-1) % (p*p)
    assert (pow(a, p, q) + pow(b, p, q) + 1) % q == 0
    v = (1 - pow(a*b, p, q)) % q
    assert pow(theta, p, q) == v != 0
    logs = {pow(zeta, j, q): j for j in range(p)}
    assert len(logs) == p and pow(zeta, p, q) == 1
    row = []
    for j in range(p):
        root = theta * pow(zeta, j, q) % q
        f = (a*a-root)*(b*b-root)*(1-root)*pow(a*b, -2, q) % q
        row.append(logs[pow(f, (q-1)//p, q)])
    moments = tuple(sum(comb(j, k)*v for j, v in enumerate(row)) % p for k in range(3))
    assert moments[:2] == (0, 0) and moments[2] != 0
    return moments


def wild_unit_check(p):
    # Arithmetic in F_p[X]/X^(p-2), independent of the logarithmic expansion.
    length = p - 2
    one = [1] + [0] * (length - 1)

    def multiply(a, b):
        return [sum(a[i] * b[n-i] for i in range(n+1)) % p
                for n in range(length)]

    def power(a, exponent):
        result = one
        while exponent:
            if exponent % 2:
                result = multiply(result, a)
            a = multiply(a, a)
            exponent //= 2
        return result

    w = one
    for j in range(1, p):
        unit = [comb(j, k+1) % p for k in range(length)]
        w = multiply(w, power(unit, j*(j-1)))
    bernoulli = [1]
    for n in range(1, p-2):
        total = sum(comb(n+1, j) * b for j, b in enumerate(bernoulli))
        bernoulli.append(-total * pow(n+1, -1, p) % p)
    expected = one.copy()
    expected[-1] = bernoulli[-1] * pow((p-3)*factorial(p-3), -1, p) % p
    assert power(w, p-1) == expected
    return expected[-1]


def tame_quadratic_check(p):
    def value(u, v):
        return -2*(u*u-u*v+v*v) % p

    for u, v in product(range(p), repeat=2):
        for r, s in ((1, 0), (0, 1), (-1, 2)):
            change = value(r, s) + 2*r*(v-2*u) + 2*s*(u-2*v)
            assert (value(u+r, v+s)-value(u, v)-change) % p == 0
        assert (value(2*u, 2*v)-4*value(u, v)) % p == 0
        if (u or v) and (u == 0 or v == 0 or u == v):
            assert value(u, v) != 0


if __name__ == "__main__":
    for p, n in product((5, 7, 11, 37), (1, 2)):
        module_check(p, n)
    for p in (37, 47, 53, 59, 67, 101):
        d = (3*p-5)//2
        assert ((d-2)**2 > 4*(1+p*(p-1)//2)) == (p >= 47)
    print("8 cyclic modules, weight multiplicities and 6 class tower thresholds checked")
    print("Independent rational parameter (tame prime, numerator, denominator):",
          independent_parameter(37, 3))
    for data in ((5, 191, 129, 99, 155, 49), (37, 17317, 16930, 17036, 16671, 11220)):
        print("Finite Fermat point; p, q, three moments:", data[:2], finite_fermat_example(*data))
    for p in (7, 11, 19, 37, 43):
        tame_quadratic_check(p)
        print("Tame phase differences and axes checked; wild coefficient:", p, wild_unit_check(p))
