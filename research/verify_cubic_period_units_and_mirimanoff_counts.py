"""Finite residue, class-number-bound and cubic-coset checks in the companion note."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt
import argparse


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def bernoulli_mod(p):
    # (z/(exp(z)-1)) * ((exp(z)-1)/z) = 1, through degree p-2.
    factorial = [1]
    for n in range(1, p):
        factorial.append(factorial[-1] * n % p)
    inv = [pow(b, -1, p) for b in factorial]
    b = [1]
    for n in range(1, p - 1):
        b.append(-sum(b[n-j] * inv[j+1] for j in range(1, n+1)) % p)
    return [a * h % p for a, h in zip(b, factorial)]


def min_order_root(p, order):
    return next(x for x in range(2, p) if pow(x, order, p) == 1 and
                all(pow(x, a, p) != 1 for a in range(1, order) if order % a == 0))


def low_order(p, order, bernoulli):
    n = (p-1)//2
    t = min_order_root(p, order)
    b = 4 if order == 4 else 3
    terms = [pow(t, a, p) for a in range(p)]
    selector = {a for a in range(1, p) if a % b in ((2, 3) if b == 4 else (2,))}
    assert {p-a for a in selector} == selector
    nonzero_orders = set()
    simultaneous = 0
    for even in range(2, p-1, 2):
        powers = [pow(a, even, p) for a in range(p)]
        m = even + 1
        direct = sum(u*v for u, v in zip(powers, terms)) % p
        residue = sum(powers[a] for a in selector)
        if order == 6:
            expected = (t-1)*(2*t-1)*(1+2*powers[2])*residue
        else:
            expected = (t-1)*(t-pow(t, -1, p))*residue
        assert (2*direct-expected) % p == 0, (p, order, m)
        if direct:
            nonzero_orders.add((p-1)//gcd(even, p-1))
            simultaneous += bool(bernoulli[p-m])
    assert nonzero_orders == {d for d in range(2, n+1) if n % d == 0}
    assert simultaneous >= 1
    # p^(N-1-W) <= h^- * |D|, combined bound squared after cancellation.
    assert 24**n <= 4*p**(3+2*simultaneous)*9**(n-1)
    return simultaneous


def gaussian_product(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def scalar_product(coefficients, scalars):
    return tuple(sum(a[i]*s for a, s in zip(coefficients, scalars)) for i in (0, 1))


def conductor_check(c, p):
    # Work in F_p[i] as a two-dimensional algebra, even when X^2+1 is irreducible.
    if c == 8:
        chi = [(1 if a in (1, 3) else -1 if a in (5, 7) else 0, 0) for a in range(c)]
    else:
        g = min_order_root(c, c-1)
        units = [(1, 0), (0, 1), (-1, 0), (0, -1)]
        order = 4 if c in (5, 13) else 2
        chi = [(0, 0)]*c
        for i in range(c-1):
            chi[pow(g, i, c)] = units[(4*i//order) % 4]
    assert chi[c-1] == (-1, 0)
    h = [(0, 0)]*c
    for i in range(1, c-1):
        h[i+1] = tuple(h[i][j]+chi[i][j] for j in (0, 1))
    h[0] = tuple(h[-1][j]+chi[-1][j] for j in (0, 1))
    jordan = c*c
    for q in range(2, c+1):
        if c % q == 0 and prime(q):
            jordan = jordan//(q*q)*(q*q-1)
    centered = c*sum(x*x+y*y for x, y in h)-sum(x for x, _ in h)**2-sum(y for _, y in h)**2
    assert 12*centered == c*jordan
    y = min_order_root(p, c)
    units = [a for a in range(1, c) if gcd(a, c) == 1]
    roots = [pow(y, a, p) for a in units]
    conjugate = [(chi[a][0], -chi[a][1]) for a in units]
    gauss = scalar_product(conjugate, roots)
    bernoulli = bernoulli_mod(p)
    hits = Counter()
    for j in range(2, p-1, 2):
        powers = [pow(n, j, p) for n in range(1, p)]
        u = scalar_product([h[n % c] for n in range(1, p)], powers)
        mir = []
        for root in roots:
            value = 0
            for a in reversed(powers):
                value = (value+a)*root % p
            mir.append(value)
        lhs = scalar_product(conjugate, [a*pow(root-1, -1, p) for a, root in zip(mir, roots)])
        rhs = gaussian_product(gauss, u)
        assert all((s-t) % p == 0 for s, t in zip(lhs, rhs))
        if bernoulli[p-1-j]:
            hits['union'] += any(mir)
            for a, val in zip(units, mir):
                hits[a] += bool(val)
    return hits['union'], max(hits[a] for a in units)


def distribution_check(p, c, upper, weights):
    s = upper//c
    new_primes = [q for q in range(2, s+1) if prime(q) and s % q == 0 and c % q]
    generator = min_order_root(p, upper)
    high = [pow(generator, a, p) for a in range(1, upper) if gcd(a, upper) == 1]
    low = sorted({pow(t, s, p) for t in high})
    cases = 0
    for m in weights:
        coeff = [pow(a, m-1, p) for a in range(1, p)]
        reads = {}
        for t in set(high + low):
            v = 0
            for a in reversed(coeff):
                v = (v+a)*t % p
            reads[t] = v*pow(1-t, -1, p) % p
        for t in low:
            direct = sum(reads[z] for z in high if pow(z, s, p) == t)
            image = 0
            for size in range(len(new_primes)+1):
                for subset in combinations(new_primes, size):
                    d = 1
                    for q in subset:
                        d *= q
                    before = pow(t, pow(d, -1, c), p)
                    image += (-1)**size*pow(s//d, m, p)*reads[before]
            assert (direct-image) % p == 0, (p, c, upper, m, t)
            cases += 1
    return cases


def values_at_roots(p):
    return {c for c in range(1, isqrt(4*p//27)+1)
            if isqrt(4*p-27*c*c)**2 == 4*p-27*c*c}


def strip_small_factors(n, factors):
    for prime_factor in factors:
        while n % prime_factor == 0:
            n //= prime_factor
    return n


def common_coset_roots(p):
    f = (p-1)//3
    values = sorted({pow(a, f, p) for a in range(1, p)})
    buckets = [values.index(pow(a, f, p)) for a in range(1, p)]
    roots = set()
    for t in range(2, p):
        z = 1
        totals = [0, 0, 0]
        for bucket in buckets:
            z = z*t % p
            totals[bucket] += z
        if all(x % p == 0 for x in totals):
            roots.add(t)
    return roots


def orbit(t, p):
    v = (1-t) % p
    w = -t*pow(v, -1, p) % p
    return {t, v, w, pow(t, -1, p), pow(v, -1, p), pow(w, -1, p)}


def seven_patterns(p):
    f = (p-1)//3
    coeff = [[pow(a, e, p) for a in range(1, p)] for e in (f, 2*f)]
    reads = {}
    for t in range(2, p):
        z, sums = 1, [0, 0]
        for b, c in zip(*coeff):
            z = z*t % p
            sums[0] += b*z
            sums[1] += c*z
        reads[t] = tuple(s*pow(1-t, -1, p) % p for s in sums)
    survives = Counter()
    seen = set()
    for t in range(2, p):
        if t in seen:
            continue
        points = orbit(t, p)
        seen.update(points)
        cyclic = (t, pow(1-t, -1, p), (1-pow(t, -1, p)) % p)
        rows = [tuple(reads[v][i] for v in cyclic) for i in (0, 1)]
        if len(points) != 6:
            continue
        sums_zero = all(sum(row) % p == 0 for row in rows)
        equal = all(len(set(row)) == 1 for row in rows)
        pair = sums_zero and any(all(row[j] == 0 for row in rows) for j in range(3))
        mean = any(all((3*row[j]-sum(row)) % p == 0 for row in rows) for j in range(3))
        survives['7 only'] += pair or equal
        survives['5 and 7'] += sums_zero or mean
    return survives


def gcd_range(bound):
    from flint import nmod_poly
    count = Counter()
    extra = {}
    for p in range(7, bound+1, 6):
        if not prime(p):
            continue
        cube_char = [pow(a, (p-1)//3, p) for a in range(p)]
        first, second = sorted(set(cube_char)-{0})[:2]
        poly = [nmod_poly([int(n == key) for n in cube_char], p) for key in (first, second)]
        common = {int(root) for root, _ in poly[0].gcd(poly[1]).roots()}-{0, 1}
        if common != {p-1}:
            extra[p] = sorted(common)
        index, = values_at_roots(p)
        count['all'] += 1
        count['23-smooth'] += strip_small_factors(index, (2, 3)) == 1
        count['235-smooth'] += strip_small_factors(index, (2, 3, 5)) == 1
    print('Common roots by polynomial gcd through', bound, dict(count), 'exceptions', extra)


def main():
    orders = Counter()
    selected = {}
    for p in range(5, 251):
        if not prime(p):
            continue
        bernoulli = bernoulli_mod(p)
        for order in (3, 4, 6):
            if (p-1) % order == 0:
                count = low_order(p, order, bernoulli)
                orders[order] += 1
                if p in (37, 73, 193, 241):
                    selected[p, order] = count
    print('Low-order pairs through p=250:', dict(orders))
    print('Simultaneous nonzero regular weights:', selected)
    samples = [(5, 31), (5, 41), (7, 43), (8, 73), (11, 67), (13, 79), (13, 157)]
    print('General conductors, union and largest individual witness counts:',
          {(c, p): conductor_check(c, p) for c, p in samples})
    distribution_samples = [(421, 3, 210), (421, 4, 60), (421, 5, 35),
                            (421, 7, 21), (433, 6, 432), (157, 13, 156)]
    print('Exact primitive distribution identities:',
          sum(distribution_check(p, c, upper, (3, 5, 11, p-2))
              for p, c, upper in distribution_samples))

    census = Counter()
    accidental = {}
    seven_cases = []
    for p in range(7, 1000, 6):
        if not prime(p):
            continue
        index, = values_at_roots(p)
        smooth23 = strip_small_factors(index, (2, 3)) == 1
        smooth235 = strip_small_factors(index, (2, 3, 5)) == 1
        census['all cubic primes'] += 1
        if index % 7 == 0 and strip_small_factors(index, (2, 3, 5, 7)) == 1:
            cases = seven_patterns(p)
            seven_cases.append((p, index, cases['7 only' if index % 5 else '5 and 7']))
        if not smooth235:
            continue
        census['235-smooth'] += 1
        roots = common_coset_roots(p)
        assert p-1 in roots
        if roots != {p-1}:
            accidental[p] = sorted(roots-{p-1})
        if smooth23:
            census['23-smooth'] += 1
            if any(orbit(t, p) <= roots for t in roots):
                census['complete orbits (23-smooth primes with any)'] += 1
        elif roots == {p-1}:
            census['235-only, diagonal edge forced'] += 1
    print('Cubic primes through 999:', dict(census))
    print('235-smooth additional common roots:', accidental)
    print('7 dividing cubic index: (p, B, surviving ordinary orbits):', seven_cases)
    p = 1093
    assert values_at_roots(p) == {12} and pow(2, p-1, p*p) == 1
    assert common_coset_roots(p) == {p-1}
    f = (p-1)//3
    reads = [sum(pow(a, j, p)*pow(2, a, p) for a in range(1, p)) % p for j in (f, 2*f)]
    assert reads == [273, 650]
    print('1093, B=12, only common root -1; M_365(2), M_729(2):', reads)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gcd-through', type=int, default=0, help='extend the cubic root census with python-flint')
    options = parser.parse_args()
    main()
    if options.gcd_through:
        gcd_range(options.gcd_through)
