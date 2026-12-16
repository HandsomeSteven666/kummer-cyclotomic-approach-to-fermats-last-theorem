"""Direct finite-field and finite-vector-space checks for the three-root test."""

from itertools import product
from math import isqrt
import argparse


def prime(n):
    return n >= 2 and all(n % t for t in range(2, isqrt(n) + 1))


def table(p, q):
    assert prime(p) and prime(q) and (q-1) % (p*p) == 0
    e = (q-1)//p
    assert pow(p, e, q) == 1
    xi = next(pow(g, e, q) for g in range(2, q) if pow(g, e, q) != 1)
    log = {pow(xi, i, q): i for i in range(p)}
    values = {a: log[pow((1-pow(xi, a, q)) % q, e, q)] for a in range(1, p)}
    assert all(values[a] == values[p-a] for a in values)
    assert sum(values.values()) % p == 0
    spectrum = frozenset(k for k in range(2, p-1, 2)
                         if sum(pow(a, -k, p)*y for a, y in values.items()) % p)
    return xi, values, spectrum


def convolution(p, a, b):
    return [sum(a[x]*b[h*pow(x, -1, p) % p] for x in a) % p for h in range(1, p)]


def first_representatives(p, upper):
    examples = {}
    for q in range(1+p*p, upper+1, p*p):
        if not prime(q) or pow(p, (q-1)//p, q) != 1:
            continue
        xi, f, support = table(p, q)
        if support not in examples:
            examples[support] = q, xi, f
    for i, (_, _, a) in examples.items():
        for j, (_, _, b) in examples.items():
            assert (not any(convolution(p, a, b))) == i.isdisjoint(j)
    print("p =", p, "first q by support:", {tuple(sorted(k)): v[0] for k, v in examples.items()})
    return examples


def rank(matrix, p):
    data = [list(row) for row in matrix]
    row = 0
    for col in range(3):
        pivot = next((i for i in range(row, len(data)) if data[i][col] % p), None)
        if pivot is None:
            continue
        data[row], data[pivot] = data[pivot], data[row]
        scale = pow(data[row][col], -1, p)
        data[row] = [v*scale % p for v in data[row]]
        for i in range(row + 1, len(data)):
            scale = data[i][col]
            data[i] = [(v-scale*w) % p for v, w in zip(data[i], data[row])]
        row += 1
    return row


def matrices_of_rank(p, rows, t):
    numerator = denominator = 1
    for i in range(t):
        numerator *= (p**rows - p**i)*(p**3 - p**i)
        denominator *= p**t - p**i
    return numerator//denominator


def check_inertia(p, r):
    vectors = list(product(range(p), repeat=3))
    good = 0
    for rows in product(vectors, repeat=r):
        before = rank(rows, p)
        good += sum(rank((*rows, extra), p) == before for extra in vectors)
    exact = sum(matrices_of_rank(p, r, t)*p**t for t in range(min(3,r)+1))
    assert good == exact
    print("inertia", p, r, good, "/", p**(3*(r+1)))


def check_two_unit_family():
    count = 0
    largest_root_set = 0
    for p in range(17, 1000, 8):
        if not prime(p):
            continue
        norms = [2**(n+2) for n in range(1, 12)]
        if not any(radicand >= 0 and isqrt(radicand)**2 == radicand
                   for b in norms for radicand in (p+b, p-b)):
            continue
        count += 1
        squares = {a*a % p for a in range(1, p)}
        coeff = [0] + [1 if a in squares else -1 for a in range(1, p)]
        roots = set()
        for t in range(2, p):
            value = 0
            for c in reversed(coeff):
                value = (value*t+c) % p
            if value == 0:
                roots.add(t)
        assert not any((1-t) % p in roots and (-t*pow(1-t, -1, p)) % p in roots for t in roots)
        largest_root_set = max(largest_root_set, len(roots))
    assert count == 34 and largest_root_set == 5
    print("2-unit family below 1000, n <= 11:", count, "primes, zero complete orbits")


def imaginary_norm(p, h):
    # Cornacchia candidates at the four square roots of -p modulo 2^(h+2).
    modulus, roots = 8, [1, 3, 5, 7]
    for _ in range(3, h+2):
        roots = [r for t in roots for r in (t, t+modulus)
                 if (r*r+p) % (2*modulus) == 0]
        modulus *= 2
    for t in roots:
        a, b = modulus, t
        while b*b > modulus:
            a, b = b, a % b
        z, remainder = divmod(modulus-b*b, p)
        y = isqrt(z)
        if not remainder and y % 2 and y*y == z:
            assert b*b + p*y*y == 2**(h+2)
            return b, y
    raise AssertionError((p, h))


def two_axes_left(roots, p):
    return any(sum(x in roots for x in (t, (1-t) % p, -t*pow(1-t, -1, p) % p)) >= 2
               for t in roots)


def check_3511():
    p = 3511
    x, y = imaginary_norm(p, 41)
    assert (x, y) == (629357, 48913) and y % p == 3270
    squares = {a*a % p for a in range(1, (p+1)//2)}
    coeff = [0]+[1 if a in squares else -1 for a in range(1, p)]
    roots = set()
    for t in range(2, p):
        value = 0
        for c in reversed(coeff):
            value = (value*t+c) % p
        if value == 0:
            roots.add(t)
    assert roots == {1330, 2822} and not two_axes_left(roots, p)
    print("3511: exact norm and the only two Fekete roots", sorted(roots))


def quadratic_range():
    from flint import nmod_poly
    from verify_cuspidal_mirimanoff_jacobi_witnesses import reduced_class_number
    count = low = 0
    for p in range(7, 10000, 8):
        if not prime(p):
            continue
        h = reduced_class_number(-p)
        _, y = imaginary_norm(p, h)
        assert y % p
        low += 2**(h+2) <= p**3
        squares = {a*a % p for a in range(1, (p+1)//2)}
        f = nmod_poly([0]+[1 if a in squares else -1 for a in range(1, p)], p)
        var = nmod_poly([0, 1], p)
        roots = {int(t) for t, _ in f.gcd(var**p-var).roots()} - {0, 1}
        assert not two_axes_left(roots, p)
        count += 1
    assert (count, low) == (308, 113)
    print("Imaginary quadratic two-unit and two-axis test:", count, "primes below 10000,", low, "small class numbers")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--quadratic-range", action="store_true", help="Also check 308 primes using python-flint")
    args = parser.parse_args()
    for p in (5, 7):
        examples = first_representatives(p, 15000 if p == 5 else 880000)
        assert len(examples) == 2**((p-3)//2)
        assert sum(sum(bool(c) for c in row) <= 1
                   for row in product(range(p), repeat=3)) == 3*p-2
    for dim in (0,1,2):
        check_inertia(3, dim)
    check_inertia(5, 1)
    check_two_unit_family()
    check_3511()
    if args.quadratic_range:
        quadratic_range()
