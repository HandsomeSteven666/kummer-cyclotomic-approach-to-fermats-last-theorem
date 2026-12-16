"""Exact polynomial resultants and four cubic norm-form supports."""

from collections import Counter
from math import gcd, isqrt

from flint import fmpz_poly

from verify_cubic_period_units_and_mirimanoff_counts import (
    min_order_root, prime, strip_small_factors, values_at_roots,
)


def verify_resultants(p):
    f = (p-1)//3
    classes = [pow(a, f, p) for a in range(p)]
    first, second = sorted(set(classes)-{0})[:2]
    x = fmpz_poly([int(v == first) for v in classes])
    y = fmpz_poly([int(v == second) for v in classes])
    integral_norm = x*x+x*y+y*y
    checked = 0
    single_only = []
    for c in range(3, p):
        if (p-1) % c:
            continue
        resultant = int(fmpz_poly.cyclotomic(c).resultant(integral_norm))
        assert resultant
        generator = min_order_root(p, c)
        common = 0
        for i in range(1, c):
            if gcd(i, c) != 1:
                continue
            t = pow(generator, i, p)
            a, b = int(x(t)) % p, int(y(t)) % p
            common += not (a or b)
            if (a or b) and (a*a+a*b+b*b) % p == 0:
                single_only.append((c, t))
        assert resultant % p**(2*common) == 0
        checked += 1
    return checked, single_only


def polynomial_data(p):
    B, = values_at_roots(p)
    L = isqrt(4*p-27*B*B)
    if L % 3 != 1:
        L = -L
    assert L*L+27*B*B == 4*p and (L-B) % 2 == 0
    return B, L


def forms(B, L, u, v):
    return (u*u-u*v+v*v,
            B*(u**3+v**3)+((L-3*B)//2)*u*u*v-((L+3*B)//2)*u*v*v)


def verify_period_differences(p):
    q = 1+p
    while not prime(q):
        q += p
    eta = next(pow(a, (q-1)//p, q) for a in range(2, q) if pow(a, (q-1)//p, q) != 1)
    g = min_order_root(p, p-1)
    f = (p-1)//3
    periods = [sum(pow(eta, pow(g, i+3*j, p), q) for j in range(f)) % q for i in range(3)]
    raw = [(periods[i]-periods[(i+1) % 3]) % q for i in range(3)]
    B, L = polynomial_data(p)
    for sign in (-1, 1):
        for step in (-1, 1):
            ds = [sign*raw[i*step % 3] % q for i in range(3)]
            if ds[0]*ds[1]*ds[2] % q != p*B % q:
                continue
            if (ds[0]**2*ds[1]+ds[1]**2*ds[2]+ds[2]**2*ds[0]) % q != (p*((L-3*B)//2)) % q:
                continue
            for u in range(-3, 5):
                for v in range(-2, 4):
                    Q, C = forms(B, L, u, v)
                    for i in range(3):
                        value = u*ds[i]+v*ds[(i+1) % 3]
                        assert (value**3-p*Q*value-p*C) % q == 0
            return
    raise AssertionError((p, B, L, q))


def coverage(bound):
    counts = Counter()
    new = []
    for p in range(13, bound+1, 6):
        if not prime(p):
            continue
        B, L = polynomial_data(p)
        values = [forms(B, L, *uv)[1] for uv in ((1, 0), (1, -1), (3, 1), (1, 3))]
        assert values == [B, -L, 10*B+3*L, 10*B-3*L]
        assert all(n % p for n in values)
        for i, n in enumerate(values):
            assert all(strip_small_factors(gcd(n, m), (2, 3, 5)) == 1 for m in values[:i])
        old = strip_small_factors(B, (2, 3)) == 1
        current = any(strip_small_factors(abs(n), (2, 3)) == 1 for n in values)
        five = any(strip_small_factors(abs(n), (2, 3, 5)) == 1 for n in values)
        counts['all'] += 1
        counts['B alone'] += old
        counts['any of four 23-smooth'] += current
        counts['any of four 235-smooth'] += five
        if current and not old and len(new) < 10:
            new.append((p, values))
    return dict(counts), new


def bounded_directions(bound, radius):
    directions = [(u, v) for u in range(-radius, radius + 1)
                  for v in range(radius + 1) if gcd(u, v) == 1]
    only_two_three = with_five = 0
    unresolved_diagonal = []
    for p in range(13, bound + 1, 6):
        if not prime(p):
            continue
        B, L = polynomial_data(p)
        sees_five = False
        for u, v in directions:
            Q, C = forms(B, L, u, v)
            if (Q*C) % p == 0:
                continue
            residual = strip_small_factors(abs(C), (2, 3))
            if residual == 1:
                only_two_three += 1
                with_five += 1
                break
            if strip_small_factors(residual, (5,)) == 1:
                sees_five = True
        else:
            if sees_five:
                with_five += 1
                half_cubic = sum(pow(j, -3, p) for j in range(1, (p+1)//2)) % p
                if half_cubic == 0:
                    unresolved_diagonal.append(p)
    return only_two_three, with_five, unresolved_diagonal


def main():
    total, examples = 0, []
    for p in range(7, 160, 6):
        if prime(p):
            checked, single = verify_resultants(p)
            total += checked
            if single:
                examples.append((p, single[:2]))
            verify_period_differences(p)
    print('Nonzero integral resultants verified:', total)
    print('One-sided zeros at primitive arguments:', examples[:5])
    print('Four norm forms through p=30000, starting at 13:', coverage(30000))
    print('Primitive directions of radius 16, two smooth supports and remaining diagonal:',
          bounded_directions(30000, 16))


if __name__ == '__main__':
    main()
