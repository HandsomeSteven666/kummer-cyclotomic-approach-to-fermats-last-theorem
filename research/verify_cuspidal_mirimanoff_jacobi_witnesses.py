"""Exact checks for the cuspidal Mirimanoff and Jacobi-sum criteria."""

from math import comb, isqrt


CASES = (
    (37, 32, 149, 2, 24, 12),
    (59, 44, 709, 2, 7, 21),
    (67, 58, 269, 2, 54, 59),
    (101, 68, 607, 3, 23, 22),
    (103, 24, 619, 2, 47, 19),
    (131, 22, 263, 5, 86, 99),
)


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def mirimanoff(x, m, p):
    return sum(pow(n, m - 1, p) * pow(x, n, p) for n in range(1, p)) % p


def orbit(x, p):
    y = (1 - x) % p
    return {x, y, pow(x, -1, p), pow(y, -1, p),
            -x * pow(y, -1, p) % p, -y * pow(x, -1, p) % p}


def jacobi_digit(p, r, ell, g):
    assert prime(ell) and (ell - 1) % p == 0
    logarithm = {pow(g, n, ell): n for n in range(ell - 1)}
    assert len(logarithm) == ell - 1
    exponents = [(logarithm[x] + logarithm[(1 - x) % ell]) % p
                 for x in range(2, ell)]
    xi = pow(g, (ell - 1) // p, ell)
    for a in range(1, p):
        residue = sum(pow(xi, a * t, ell) for t in exponents) % ell
        assert (residue == 0) == (a <= (p - 1) // 2)
    # Coefficients of J(exp Z), then of log(J(exp Z)/J(1)).
    series = []
    factorial = 1
    for n in range(r + 1):
        factorial = factorial * max(n, 1) % p
        total = sum(pow(t, n, p) for t in exponents)
        series.append(total * pow(factorial, -1, p) % p)
    log = [0]
    for n in range(1, r + 1):
        term = n * series[n] - sum(j * log[j] * series[n - j] for j in range(1, n))
        log.append(term * pow(n * series[0], -1, p) % p)
    return log[r]


def bernoulli_numbers(p, limit):
    values = [1]
    for m in range(1, limit + 1):
        s = sum(comb(m + 1, i) * b for i, b in enumerate(values))
        values.append(-s * pow(m + 1, -1, p) % p)
    return values


def bernoulli_at(x, m, bernoulli, p):
    return sum(comb(m, i) * bernoulli[i] * pow(x, m - i, p)
               for i in range(m + 1)) % p


def reduced_class_number(disc):
    count = 0
    for a in range(1, isqrt(abs(disc) // 3) + 1):
        for b in range(-a, a + 1):
            if (b * b - disc) % (4 * a):
                continue
            c = (b * b - disc) // (4 * a)
            if a <= c and not (b < 0 and (a == c or abs(b) == a)):
                count += 1
    return count


def check_sixth_roots(p):
    roots = [x for x in range(2, p) if (x*x - x + 1) % p == 0]
    numbers = bernoulli_numbers(p, p - 2)
    for x in roots:
        for m in range(2, p - 1):
            if m % 2 == 0:
                factor = (pow(2, m, p) - 1) * (pow(3, m, p) - 1) * numbers[m]
            else:
                generalized = (2 * pow(3, m - 1, p)
                               * bernoulli_at(pow(3, -1, p), m, numbers, p))
                factor = (2*x - 1) * (pow(2, m, p) + 1) * generalized
            assert mirimanoff(x, m, p) == (x - 1) * factor * pow(2*m, -1, p) % p


def check_quadratic(p):
    roots = [x for x in range(2, p) if (x*x - x + 1) % p == 0]
    h = reduced_class_number(-3 * p)
    signs = {(x*x) % p for x in range(1, p)}
    assert -h == sum(1 if b in signs else -1 for b in range(2, p, 3))
    for x in roots:
        m = (p + 1) // 2
        digit = mirimanoff(x, m, p)
        assert digit and digit == -h * (x-1) * (2*x-1) * (pow(2,m,p)+1) * pow(2,-1,p) % p
    return h


def integral_pell_unit(d):
    """Least x+y*sqrt(d)>1 of norm one in Z[sqrt(d)], by convergents."""
    root = isqrt(d)
    offset, denominator, partial = 0, 1, root
    x_before, x, y_before, y = 1, partial, 0, 1
    while x*x - d*y*y != 1:
        offset = denominator * partial - offset
        denominator = (d - offset*offset) // denominator
        partial = (root + offset) // denominator
        x_before, x = x, partial*x + x_before
        y_before, y = y, partial*y + y_before
    return x, y


def main():
    for p, k, ell, g, expected_c, expected_digit in CASES:
        r = p - k
        assert prime(p) and bernoulli_numbers(p, k)[k] == 0
        c = sum(pow(a, -p*r, p*p) for a in range(1, (p+1)//2)) % (p*p)
        assert c == p * expected_c
        digit = jacobi_digit(p, r, ell, g)
        assert digit == expected_digit
        wild = {x for x in range(2, p)
                if (pow(x, p, p*p) + pow(1-x, p, p*p) - 1) % (p*p) == 0}
        remaining = {x for x in wild if all(mirimanoff(y, k, p) == 0 for y in orbit(x, p))}
        print(p, k, ell, g, c//p, digit, sorted(wild), sorted(remaining))
    primes = [p for p in range(7, 200) if p % 6 == 1 and prime(p)]
    for p in primes:
        check_sixth_roots(p)
    print("Both sixth-root identities, all interior weights at", len(primes), "primes below 200")
    quadratic = [p for p in range(13, 3000, 12) if prime(p)]
    for p in quadratic:
        check_quadratic(p)
    print("Quadratic class-number identity at", len(quadratic), "primes below 3000")
    other = [p for p in range(7, 3000, 12) if prime(p)]
    for p in other:
        x, y = integral_pell_unit(3*p)
        roots = [t for t in range(2, p) if (t*t-t+1) % p == 0]
        # D=3p is odd. The index of this order's units in the full
        # units divides 3, by reduction mod 2; -1 is not a norm mod 3.
        assert x*x - 3*p*y*y == 1
        for t in roots:
            assert (mirimanoff(t, (p-1)//2, p) == 0) == (p % 24 == 19 or y % p == 0)
        for t in range(2, p):
            if (t*t+t+1) % p == 0:
                assert (mirimanoff(t, (p-1)//2, p) == 0) == (y % p == 0)
    print("Real quadratic Pell equivalence in both other residue classes at", len(other), "primes below 3000")
    even_primes = [p for p in range(5, 3000, 4) if prime(p)]
    for p in even_primes:
        for d in (3, 4):
            if (p-1) % d:
                continue
            h = reduced_class_number(-d*p)
            for t in range(2, p):
                if pow(t, d, p) != 1 or t == p-1:
                    continue
                expected = -h*(t-1)*(t-pow(t,-1,p))*pow(2,-1,p) % p
                assert expected and mirimanoff(t, (p+1)//2, p) == expected
    print("Order-three and order-four Fekete identities at", len(even_primes), "primes below 3000")
    print("Wild-lift survivors (p, h(-3p), B_2 test and middle odd moment):")
    for p in (13, 181, 2521):
        x = next(x for x in range(2, p) if (x*x-x+1) % p == 0)
        print(p, x, check_quadratic(p), mirimanoff(x, p-2, p), mirimanoff(x, (p+1)//2, p))
    for p, disc, m, y_residue, six, three in ((1093, 1093, 547, 596, 394, 926),
                                              (3511, 10533, 1755, 1012, 2379, 2825)):
        assert pow(2, p-1, p*p) == 1
        x, y = integral_pell_unit(disc)
        assert x*x - disc*y*y == 1 and y % p == y_residue
        for sign, expected in ((-1, six), (1, three)):
            root = next(t for t in range(2, p) if (t*t + sign*t + 1) % p == 0)
            assert mirimanoff(root, m, p) == expected
        print("Wieferich example", p, "Pell coefficient mod p", y_residue, "moments", six, three)


if __name__ == "__main__":
    main()
