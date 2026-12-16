"""Exact finite checks for the one-ratio power and external-prime manuscript."""

from functools import cache
from itertools import combinations, permutations
from math import gcd, isqrt


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def divisors(n):
    return [k for k in range(1, n + 1) if n % k == 0]


def ord_mod(a, p):
    return next(k for k in divisors(p - 1) if pow(a, k, p) == 1)


def polynomial_with_roots(roots, p):
    coeffs = [1]
    for root in roots:
        following = [0] * (len(coeffs) + 1)
        for degree, coeff in enumerate(coeffs):
            following[degree] -= coeff * root
            following[degree + 1] += coeff
        coeffs = [value % p for value in following]
    return coeffs


def all_tests_for_field(p):
    full_group = list(range(1, p))
    generator = next(t for t in full_group if ord_mod(t, p) == p - 1)

    @cache
    def logarithm(s, z):
        return sum(pow(z, k, p) * pow(k, -s, p) for k in full_group) % p

    @cache
    def mask(z, reverse):
        return sum(1 << i for i in range(2, p - 1)
                   if logarithm(p - i if reverse else i, z))

    shift_count = compatible_count = teich_count = 0
    for d in divisors(p - 1)[1:]:
        h = (p - 1) // d
        roots = [pow(generator, i * h, p) for i in range(d)]

        # Sham supports test the exact Fourier equality also when both sides are nonzero.
        for missing in ([], roots[1:2], roots[1::3], roots[1::2]):
            w = len(missing)
            coefficients = polynomial_with_roots([pow(z, -1, p) for z in missing], p)
            for j in range(1, min(d, 4) + 1):
                bins = [sum(pow(a + i * d, -j, p) for i in range(h)) % p
                        for a in range(1, d + 1)]
                for a in range(1, d - w + 1):
                    left = sum(coeff * bins[a + k - 1] for k, coeff in enumerate(coefficients))
                    right = sum(pow(z, -a, p) * logarithm(j, z)
                                * sum(coeff * pow(z, -k, p) for k, coeff in enumerate(coefficients))
                                for z in roots)
                    assert (d * left - right) % p == 0
                    shift_count += 1

        # All self-compatible points in each subgroup, then all pairwise-compatible subsets.
        candidates = [z for z in roots if z != 1 and mask(z, False) & mask(z, True) == 0]
        for size in range(1, len(candidates) + 1):
            for selected in combinations(candidates, size):
                if any(mask(x, False) & mask(y, True) for x in selected for y in selected):
                    continue
                use = [1, *selected]
                e = len(use)
                assert all(logarithm(j, z) == 0 for z in use for j in range(2, e + 1))
                assert e * (e - 1) <= min(p - 3, 2 * h * (d - e + 1) - 2)
                if all(logarithm(1, z) == 0 for z in use):
                    assert e * e <= min(p - 2, h * (d - e + 1) - 1)
                compatible_count += 1

        if d in (3, 4, 6):
            for u in roots:
                if ord_mod(u, p) != d:
                    continue
                z = pow(u, p, p * p)
                if d == 6:
                    assert (1 - z - pow(z, -1, p * p)) % (p * p) == 0
                else:
                    factor = 3 if d == 3 else 2
                    assert ((1 - z) ** 2 + factor * z) % (p * p) == 0
                teich_count += 1
    return shift_count, compatible_count, teich_count


def factorize(n):
    out = {}
    k = 2
    while k * k <= n:
        while n % k == 0:
            out[k] = out.get(k, 0) + 1
            n //= k
        k = k + 1 if k == 2 else k + 2
    if n > 1:
        out[n] = 1
    return out


@cache
def homogeneous_phi(n, u, v):
    product = 1
    for k in divisors(n)[:-1]:
        product *= homogeneous_phi(k, u, v)
    value, remainder = divmod(u ** n - v ** n, product)
    assert not remainder
    return value


def check_prime_orders():
    raw = shallow = shifted = 0
    for p in (5, 7):
        for u, v in [(2, 1), (3, -1), (1, 2), (-2, 1)]:
            d = ord_mod(v * pow(u, -1, p) % p, p)
            for m in range(1, d):
                f = homogeneous_phi(p, u ** m, v ** m)
                for r, multiplicity in factorize(f).items():
                    if r == p or gcd(r, u * v) != 1:
                        raise AssertionError((p, u, v, m, r))
                    # r can be large: ord(ratio) divides pm, so test divisors of pm.
                    ratio = v * pow(u, -1, r) % r
                    order = next(k for k in divisors(p * m) if pow(ratio, k, r) == 1)
                    assert order % p == 0 and m % (order // p) == 0
                    if order == p:
                        f1 = homogeneous_phi(p, u, v)
                        val = 0
                        while f1 % r == 0:
                            f1 //= r
                            val += 1
                        assert val == multiplicity
                    raw += 1
        for r in (2, 3, 5, 7, 11, 13):
            if r == p or pow(r, p - 1, p * p) == 1:
                continue
            if r % p == 1:
                assert (r - 1) % (p * p)
            else:
                factors = factorize(homogeneous_phi(p, r, 1))
                assert all(q % p == 1 for q in factors)
                assert any((q - 1) % (p * p) and mult % p for q, mult in factors.items())
            shallow += 1
    for n in (3, 4, 5, 6, 9, 10, 12):
        for ell in (5, 7, 11):
            if n % ell == 0:
                continue
            for u, v in [(2, 1), (-2, 1), (1, 3)]:
                assert homogeneous_phi(n, u ** ell, v ** ell) == (
                    homogeneous_phi(n, u, v) * homogeneous_phi(n * ell, u, v)
                )
                shifted += 1
    return raw, shallow, shifted


def check_four_norms():
    forms = [(1, -1, 1), (1, 3, 3), (3, 3, 1), (1, 1, 1)]
    resultants = []
    for f, g in combinations(forms, 2):
        matrix = [(*f, 0), (0, *f), (*g, 0), (0, *g)]
        det = 0
        for perm in permutations(range(4)):
            inversions = sum(i < j and pi > pj for i, pi in enumerate(perm)
                             for j, pj in enumerate(perm))
            term = (-1) ** inversions
            for i, j in enumerate(perm):
                term *= matrix[i][j]
            det += term
        resultants.append(abs(det))
    assert resultants == [28, 28, 4, 28, 4, 4]
    for a in range(-9, 10):
        for b in range(-9, 10):
            if not a * b or gcd(a, b) != 1:
                continue
            c = -a-b
            norms = [v*v-v*w+w*w for v, w in [(a, b), (b, c), (c, a)]]
            norms.append(a*a+a*b+b*b)
            assert norms == [u*a*a + v*a*b + w*b*b for u, v, w in forms]
            assert all(n % 2 for n in norms)
    return resultants


if __name__ == "__main__":
    primes = [p for p in range(7, 60) if prime(p)]
    counts = list(zip(*(all_tests_for_field(p) for p in primes)))
    print("Fourier identities, compatible sets, exact small-order lifts:", *(sum(x) for x in counts))
    print("Prime divisor orders, shallow-prime tests, homogeneous shift identities:", *check_prime_orders())
    print("Six quadratic resultants:", *check_four_norms())
