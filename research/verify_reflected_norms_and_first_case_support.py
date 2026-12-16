"""Check the reflected norm weights and the three-side leading-coefficient test."""

from argparse import ArgumentParser
from itertools import combinations, product
from math import factorial, gcd

from flint import fmpz_poly, nmod_poly
from sympy import bernoulli, factorint, primerange, primitive_root


def bernoulli_mod(p):
    factorials = [1]
    for j in range(1, p):
        factorials.append(factorials[-1] * j % p)
    series = [pow(v, -1, p) for v in factorials[1:]]
    inverse = nmod_poly(series, p).inverse_series_trunc(p - 2)
    return {n: int(inverse[n]) * factorials[n] % p for n in range(2, p - 1, 2)}


def cumulant_at_all_slopes(p, n, powers, chirp, inv_chirp):
    # DFT of j^(n-1) along all nonzero r=g^i, by one ordinary convolution.
    order = p - 1
    coeff = [pow(order, n - 1, p)] + [pow(j, n - 1, p) for j in range(1, order)]
    reversed_poly = nmod_poly([(a*b) % p for a, b in zip(coeff, inv_chirp)][::-1], p)
    conv = reversed_poly * chirp
    values = [0] * p
    for i, r in enumerate(powers):
        if r == 1:
            continue
        reciprocal = pow(1 - r, -1, p)
        t = -r * reciprocal % p
        values[t] = -int(conv[i + order - 1]) * inv_chirp[i] * reciprocal % p
    return values


def geometric_data(p):
    generator = int(primitive_root(p))
    powers = [1]
    for _ in range(1, p-1):
        powers.append(powers[-1] * generator % p)
    chirp = [powers[(i*(i-1)//2) % (p-1)] for i in range(2*p-3)]
    inverse = [powers[(-i*(i-1)//2) % (p-1)] for i in range(p-1)]
    return powers, nmod_poly(chirp, p), inverse


def direct_check(p, data, numbers):
    t = nmod_poly([0, 1], p)
    factor = t * (1-t)
    cumulant = t
    for n in range(2, p-1):
        cumulant = factor * cumulant.derivative()
        if n % 2:
            continue
        values = cumulant_at_all_slopes(p, n, *data)
        assert all(int(cumulant(u)) == values[u] for u in range(2, p))
        a, b = bernoulli(n).as_numer_denom()
        assert int(a) * pow(int(b), -1, p) % p == numbers[n]


def scan(limit):
    rows = pairs = candidates = two_zeros = three_values = 0
    exceptional = []
    for p in primerange(5, limit + 1):
        numbers = bernoulli_mod(p)
        irregular = {k for k, v in numbers.items() if not v}
        if not irregular and p > 101:
            continue
        data = geometric_data(p)
        if p <= 101:
            direct_check(p, data, numbers)
        rows += bool(irregular)
        for w in sorted(irregular):
            n = p+1-w
            if n in irregular:
                pairs += 1
                exceptional.append((p, w, n, "irregular"))
                continue
            candidates += 1
            values = cumulant_at_all_slopes(p, n, *data)
            roots = {u for u in range(2, p) if values[u] == 0}
            for u in roots:
                if pow(u, -1, p) not in roots:
                    continue
                two_zeros += 1
                own_slope = pow(1-u, -1, p)
                if n * values[own_slope] % p == numbers[n]:
                    three_values += 1
                    exceptional.append((p, w, n, u))
    print("prime limit, irregular primes, irregular leading incidences, regular candidates,"
          " oriented double zeros, triple values:", limit, rows, pairs, candidates,
          two_zeros, three_values, flush=True)
    print("exceptions:", exceptional, flush=True)


def fixed_weight_test(limit):
    x = fmpz_poly([0, 1])
    base = x * (1-x)
    cumulant = x
    remaining = []
    for n in range(2, limit+1):
        cumulant = base * cumulant.derivative()
        if n % 2 or n == 2:
            continue
        a = cumulant // base
        rev = fmpz_poly(a.coeffs()[::-1])
        bern_num, bern_den = map(int, bernoulli(n).as_numer_denom())
        # Polynomial for n*kappa_n(1/(1-x)) = B_n after clearing denominators.
        c = fmpz_poly(cumulant.coeffs()[::-1])(1-x) * (n*bern_den)
        c -= (1-x)**n * bern_num
        divisor = gcd(int(a.resultant(rev)), int(a.resultant(c)))
        divisor = gcd(divisor, int(rev.resultant(c)))
        excluded = abs(bern_num) * factorial(n+2)
        while (factor := gcd(divisor, excluded)) > 1:
            divisor //= factor
        if divisor != 1:
            for p in factorint(divisor):
                p = int(p)
                w = p+1-n
                numbers = bernoulli_mod(p)
                values = cumulant_at_all_slopes(p, n, *geometric_data(p))
                roots = [u for u in range(2, p) if values[u] == values[pow(u,-1,p)] == 0]
                triple = [u for u in roots if n*values[pow(1-u,-1,p)] % p == numbers[n]]
                remaining.append((n, p, w, numbers[w], roots, triple))
    print("regular weights through", limit, "residual (n, p, w, B_w, double, triple):",
          remaining, flush=True)
    return remaining


def exterior_weight_check():
    count = 0
    bern37 = bernoulli_mod(37)
    assert [k for k, value in bern37.items() if not value] == [32] and bern37[6]
    product37 = 1
    for j in range(1, 19):
        trace_factor = (2-pow(16, j, 149)-pow(16, -j, 149)) % 149
        product37 = product37 * pow(trace_factor, pow(j,-32,37), 149) % 149
    assert pow(product37, 4, 149) == 5
    for p in (5, 7, 11, 13, 17, 19):
        indices = list(range(2, p-1, 2))
        # Synthetic tests deliberately include self-reflection and missing global weights.
        for status in product(range(3), repeat=len(indices)-1):
            state = dict(zip(indices, (1,) + status))
            active = [k for k in indices if state[k]]
            defects = {k for k in active if state[k] == 2}
            predicted = sum(k+l == p+1 and bool({k, l} & defects)
                            for k, l in combinations(active, 2))
            for with_p in (False, True):
                lines = [(1-k, k not in defects) for k in active] + [(0, True)]
                if with_p:
                    lines.append((1, True))
                by_wedge = sum((s+t) % (p-1) == 0 and not (local_s and local_t)
                               for (s, local_s), (t, local_t) in combinations(lines, 2))
                assert predicted == by_wedge
                count += 1
    print("exterior-square weight comparisons:", count, flush=True)


def frobenius_orbits():
    """Compare the orbit sums with actual upper-unitriangular matrix multiplication."""
    count = 0
    for p in (5, 7, 11):
        def multiply(left, right):
            a, b, c, t = left
            h, k, m, s = right
            scaled_k = pow(t, -1, p) * k
            return ((a+t*h) % p, (b+scaled_k) % p,
                    (c+m+a*scaled_k) % p, t*s % p)

        for x, v, z, t in product(range(p), range(p), range(p), range(1, p)):
            frob = (x, v, (x*v+z) % p, t)
            unseen = set(range(p))
            while unseen:
                start = min(unseen)
                j, length, label_sum = start, 0, 0
                power = (0, 0, 0, 1)
                while j in unseen:
                    unseen.remove(j)
                    label_sum += j
                    length += 1
                    j = (x+t*j) % p
                    power = multiply(frob, power)
                assert j == start
                local = multiply((-start, 0, 0, 1), multiply(power, (start, 0, 0, 1)))
                assert local[0] == 0 and local[2] == (length*z-v*t*label_sum) % p
                if t != 1:
                    fixed = x * pow(1-t, -1, p) % p
                    assert local[2] == length*(z-v*t*fixed) % p
                elif x:
                    assert length == p and local[2] == 0
                else:
                    assert length == 1 and local[2] == (z-v*start) % p
                count += 1
    print("Heisenberg Frobenius orbits checked:", count, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--prime-limit", type=int, default=20000)
    parser.add_argument("--weight-limit", type=int, default=206)
    args = parser.parse_args()
    exterior_weight_check()
    frobenius_orbits()
    residual = fixed_weight_test(args.weight_limit)
    if args.weight_limit <= 206:
        assert all(not triple for _, _, _, _, _, triple in residual)
    scan(args.prime_limit)
