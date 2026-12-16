"""Exact finite certificates for the residual ideals and the reflected spectrum."""

from fractions import Fraction
from functools import cache
from itertools import combinations, islice
from math import comb, gcd, isqrt, prod

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_wendt_translation import complementary_residue, prime_factors


def bernoulli_table(limit):
    values = {0: Fraction(1), 1: Fraction(-1, 2)}
    for k in range(2, limit + 1, 2):
        values[k] = -sum(comb(k + 1, j) * b for j, b in values.items()) / (k + 1)
    return {k: abs(b.numerator) for k, b in values.items() if k >= 2}


def reflection_rank(p, indices):
    support = sorted({d - 2 for k in indices for d in (k, p - k)})
    if not support:
        return 0
    # A square minor suffices once the first rows have full column rank.
    pivots = []
    for j in range(max(support) + 1):
        if j in support:
            continue
        row = [(-1)**j * comb(d, j) % p if d >= j else 0 for d in support]
        candidate = pivots + [row]
        if nmod_mat(candidate, p).rank() == len(candidate):
            pivots.append(row)
            if len(pivots) == len(support):
                break
    return len(pivots)


@cache
def complement_value(p, d):
    bases = list(islice((g for g in range(2, p) if pow(g, d, p) != 1), 2))
    values = [complementary_residue(p, d, g) for g in bases]
    power_sum = sum(pow(a, d, p*p) for a in range(1, p)) % (p*p)
    assert len(values) == 2 and values[0] == values[1] != 0
    assert power_sum == p * values[0]
    return values[0]


def sparse_certificate():
    r = 12
    first = 1 + (2*r)*(2*r+1)//2
    second = 1 + (r+1)*(r+2)//2
    nums = bernoulli_table(first)
    multiple = set()
    for k, l in combinations(sorted(nums), 2):
        multiple.update(p for p in prime_factors(gcd(nums[k], nums[l])) if p >= l+3)
    assert sorted(multiple) == [157, 353, 379, 467, 587, 617, 631, 647, 691, 1297, 4003]
    ranks = {}
    for p in sorted(multiple):
        indices = bernoulli_indices(p)
        assert all((nums[k] % p == 0) == (k in indices) for k in nums if k <= p-3)
        rank = reflection_rank(p, indices)
        assert rank == 2 * len(indices)
        ranks[p] = (indices, rank)
    exceptional = set()
    for k in range(2*r+4, second+1, 2):
        for d in range(2, 2*r+3, 2):
            exceptional.update((p, k) for p in prime_factors(gcd(nums[k], 2**d-1))
                               if p >= k+3 and p not in multiple)
    assert exceptional == {(683, 32)}
    small = {(p, k) for k in range(2, 2*r+3, 2) for p in prime_factors(nums[k])
             if p >= k+3 and p not in multiple}
    assert len(small) == 8
    checks = sorted((p, k, p+1-k) for p, k in small | exceptional)
    checks += sorted((p, k, p-1-k) for p, k in small if k <= 2*r)
    assert len(checks) == 16
    print("Full spectra and shifted reflection ranks:", ranks, flush=True)
    for p, k, d in checks:
        assert 2 <= d <= p-3 and d % 2 == 0
        print(f"p={p}, k={k}, complementary index={d}, B mod p={complement_value(p,d)}",
              flush=True)


def wolstenholme_residue(p, divisor=2, block_size=None):
    """Compute B_(p-3) from inverse cubes up to floor(p/2) or floor(p/3)."""
    scales = {2: 2, 3: 4}
    length = p//divisor
    block = block_size or isqrt(length)
    ring = fmpz_mod_poly_ctx(p)
    x = ring.gen()
    def product_block(lo, hi):
        if hi-lo <= 16:
            value = ring.one()
            for j in range(lo, hi):
                value *= x+j
            return value
        mid = (lo+hi)//2
        return product_block(lo, mid)*product_block(mid, hi)
    f = product_block(1, block+1)
    points = list(range(0, length-block+1, block))
    values = [list(map(int, f.multipoint_evaluate(points)))]
    for _ in range(3):
        f = f.derivative()
        values.append(list(map(int, f.multipoint_evaluate(points))))
    twice_sum = 0
    for f0, f1, f2, f3 in zip(*values, strict=True):
        inv = pow(f0, -1, p)
        first = f1*inv % p
        twice_sum = (twice_sum + f3*inv - 3*first*f2*inv + 2*first**3) % p
    for j in range(len(points)*block+1, length+1):
        twice_sum = (twice_sum+2*pow(j, -3, p)) % p
    return -twice_sum*pow(2*scales[divisor], -1, p) % p


def sparse_seventeen():
    r = 17
    first = (2*r)*(2*r+1)//2+1
    second = r*(r+1)//2+1
    bound = 2*first
    small_primes = list(primerange(11, bound+1))
    for p in small_primes:
        indices = bernoulli_indices(p)
        assert reflection_rank(p, indices) == 2*len(indices)
    nums = bernoulli_table(second)
    multiple = {p for k, l in combinations(sorted(nums), 2)
                for p in prime_factors(gcd(nums[k], nums[l])) if p > bound}
    assert multiple == {4003}
    assert reflection_rank(4003, bernoulli_indices(4003)) == 6
    extra = {(p, k) for k in range(2*r+2, second+1, 2) for j in range(2, 2*r+1, 2)
             for p in prime_factors(gcd(nums[k], 2**j-1)) if p > bound and p not in multiple}
    assert not extra
    pairs = sorted((p, k) for k in range(2, 2*r+1, 2) for p in prime_factors(nums[k])
                   if p > bound and p not in multiple)
    assert len(pairs) == 10 and len(small_primes) == 191
    print(f"Full shifted ranks at {len(small_primes)} primes <= {bound}.", flush=True)
    for p in (37, 59, 101, 16843, 2124679):
        computed = wolstenholme_residue(p)
        assert computed == wolstenholme_residue(p, divisor=3, block_size=1+isqrt(p//3))
        assert (computed == 0) == (p in (16843, 2124679))
        if p < 1000:
            assert computed == -sum(pow(j, -3, p) for j in range(1, (p+1)//2))*pow(2,-1,p) % p
    for p, k in pairs:
        assert nums[k-2] % p and (pow(2, k-2, p)-1) % p
        residue = wolstenholme_residue(p)
        assert residue == wolstenholme_residue(p, divisor=3) != 0
        print(f"p={p}, unique k={k}, B_(p-3) mod p={residue}", flush=True)


def midpoint_matrix(p, support):
    rows = []
    for j in range(1, max(support, default=0)+1):
        factor = (pow(2, j, p)-1)*(pow(3, j, p)-1) % p
        if j in support and (j % 2 or factor):
            continue
        row = []
        for d in support:
            if j > d:
                row.append(0)
                continue
            at_third = pow(-3, d-j, p)
            value = at_third if j % 2 else 2*(-1)**(d-j)-factor*at_third
            row.append(comb(d, j)*value % p)
        rows.append(row)
    return rows


def midpoint_three():
    upper = 8*3**2-1
    small = set(primerange(11, 2*upper+1))
    nums = bernoulli_table(20)
    low_even = {p for k in nums for p in prime_factors(nums[k]) if p > 2*upper}
    assert low_even == {283, 617, 691, 3617, 43867}
    primal = set()
    survivors = []
    tested = 0
    for d in range(3, 3*3**2, 2):
        bound = 3*(2**(d-1)-1)*(3**(d-1)-1)-2
        for p in prime_factors(bound):
            if p <= 2*upper:
                continue
            primal.add(p)
            for count in range(3):
                for prefix in combinations(range(3, d, 2), count):
                    support = [*prefix, d]
                    rows = midpoint_matrix(p, support)
                    rank = nmod_mat(rows, p).rank()
                    rank_without_top = nmod_mat([row[:-1] for row in rows], p).rank() if prefix else 0
                    if rank == rank_without_top:
                        survivors.append((p, tuple(support)))
                    tested += 1
    print(f"Midpoint model: {len(primal)} candidate primes, {tested} odd supports, survivors {survivors}",
          flush=True)
    assert len(primal) == 15 and tested == 523 and not survivors
    actual = small | low_even | {p for p, _ in survivors}
    for p in sorted(actual):
        indices = bernoulli_indices(p)
        if len(indices) > 3:
            continue
        support = sorted({d for k in indices for d in (k, p-k) if d <= upper})
        if support:
            assert nmod_mat(midpoint_matrix(p, support), p).rank() == len(support)
    print(f"Midpoint full-rank checks on actual spectra at {len(actual)} candidate primes.",
          flush=True)


def check_one_phase(p, q, e, u, v, rho, z, modulus):
    depth = q**e
    b0 = rho * pow(z, v, modulus) % modulus
    a0 = rho**2 * pow(z, u, modulus) % modulus
    a = (a0 - depth*pow(b0*pow(a0, -1, q), p-1, q)) % modulus
    coords = [a, (b0+depth) % modulus, 1]
    assert sum(pow(x, p, modulus) for x in coords) % modulus == 0
    b_power = pow(coords[1], p, modulus)
    assert gcd(b_power**2 + b_power + 1, modulus) == depth
    exponents = [(v-2*u) % p, (u-2*v) % p, (u+v) % p]
    assert sum(exponents) % p == 0
    is_axis = u*v*(u-v) % p == 0
    assert len(set(exponents)) == (2 if is_axis else 3)
    tested = 0
    for n, i in enumerate(coords):
        j, l = coords[(n+1) % 3], coords[(n+2) % 3]
        f = exponents[n]
        if f == 0:
            assert gcd(i*i-j*l, modulus) == depth
            continue
        xi = pow(z, f, modulus)
        A = (j*l-xi*i*i) % modulus
        assert gcd(A, modulus) == depth
        assert gcd(i*i-j*l, modulus) == 1
        def alpha(t, h):
            return (t + pow(xi, h % p, modulus)*i) * pow(t+i, -1, modulus) % modulus
        for h in range(p):
            phase = pow(xi, (1-h) % p, modulus)
            lhs = alpha(l, 1-h)*alpha(j, 1) - phase*alpha(j, h)
            assert (lhs*(j+i)*(l+i)-(1-phase)*A) % modulus == 0
            assert gcd(lhs, modulus) == (modulus if h == 1 else depth)
            tested += 1
    return tested


def local_certificate():
    points = identities = 0
    for p, q in ((11, 67), (11, 331), (13, 79), (17, 103), (19, 229)):
        for e in (1, 2, 3):
            modulus = q**(e+1)
            generator = int(primitive_root(modulus))
            phi = (q-1)*q**e
            z = pow(generator, phi//p, modulus)
            for side in (1, 2):
                rho = pow(generator, side*phi//3, modulus)
                for u, v in [(0, 1)] + [(1, t) for t in range(p)]:
                    identities += check_one_phase(p, q, e, u, v, rho, z, modulus)
                    points += 1
    print(f"{points} local points through prime powers; {identities} phase identities.",
          flush=True)


def check_direction_equations():
    for p in (11, 13, 17, 19, 23, 37):
        half = pow(2, -1, p)
        poles = (2, half, p-1)
        directions = sorted(set(range(p)) - {0, 1, *poles})
        def denominator(t):
            return prod(t-s for s in poles) % p
        matrix = [[pow(t, j, p)*pow(denominator(t), -1, p) % p for t in directions]
                  for j in range(4)]
        assert nmod_mat(matrix, p).rank() == 4
        for t in directions:
            inverse_sum = sum(pow(f % p, -1, p) for f in (t-2, 1-2*t, 1+t))
            assert (2*denominator(t)*inverse_sum - 3*(t*t-t+1)) % p == 0
        # Every 4-column minor is nonzero by the Vandermonde product.
        # Test the explicit 5-direction word, including a support near each pole.
        for offset in range(len(directions)):
            support = (directions+directions)[offset:offset+5]
            weights = [denominator(t)*pow(prod(t-u for u in support if u != t), -1, p) % p
                       for t in support]
            assert all(weights)
            assert all(sum(row[directions.index(t)]*weight for t, weight in zip(support, weights)) % p == 0
                       for row in matrix)
    print("Direction equations, pole factors and words of weight five checked for six primes.",
          flush=True)


if __name__ == "__main__":
    local_certificate()
    check_direction_equations()
    sparse_certificate()
    sparse_seventeen()
    midpoint_three()
