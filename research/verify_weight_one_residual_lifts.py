"""Finite-field Frobenius and independent local logarithms for the weight-one tower."""

from functools import lru_cache
from itertools import count
from math import prod

from flint import fmpz_mod_poly_ctx, fmpz_poly, fq_default_ctx
from sympy import bernoulli, factorint, isprime, n_order, primerange


def teich(a, p, precision):
    return pow(a, p ** (precision - 1), p**precision)


@lru_cache(maxsize=None)
def local_context(p, precision):
    working = 2 * precision + 1
    modulus = p**working
    ring = fmpz_mod_poly_ctx(modulus)
    weights = [teich(j, p, working) for j in range(p - 1)]
    return modulus, ring, ring([1] * p), weights


def local_log(p, r, precision):
    """-E log(r-xi)/(pG) modulo p**precision for r-1 a p-adic unit."""
    return projected_log(p, r, -1, precision)


def projected_log(p, constant, linear, precision):
    assert (constant + linear) % p
    modulus, ring, cyclotomic, weights = local_context(p, precision)
    coefficients = ring([constant, linear]).pow_mod(p**precision * (p - 1), cyclotomic)
    projection = sum(int(coefficients[j]) * w for j, w in enumerate(weights)) % modulus
    divisor = p ** (precision + 1)
    assert projection % divisor == 0
    return projection // divisor * pow(p - 1, -1, p**precision) % p**precision


def rational_log(p, x, precision):
    assert x % p
    modulus = p**precision
    power = pow(x, (p - 1) * modulus, modulus**2 * p)
    assert (power - 1) % modulus == 0
    return (power - 1) // modulus * pow(p - 1, -1, modulus) % modulus


@lru_cache(maxsize=None)
def residual_field(p, n, q):
    order = p**n
    degree = int(n_order(q, order))
    size = q**degree
    field = fq_default_ctx(q, degree, "T")
    for code in range(1, size):
        # Cover the entire finite field if the simple starting points do not suffice.
        digits = []
        number = code if degree == 1 else (code + q - 1) % size
        while number:
            number, digit = divmod(number, q)
            digits.append(digit)
        if not digits:
            continue
        root = field(digits) ** ((size - 1) // order)
        if root ** (order // p) != field.one():
            return field, root, size
    raise ArithmeticError("primitive p-power root missing")


def frobenius(p, n, q, mark):
    """Formula (2) at a degree-one marked K-prime, including nonsplit F_n."""
    order = p**n
    m = order // p
    s = 1 + p
    field, root, size = residual_field(p, n, q)
    generator = root**m
    twist = next(d for d in range(1, p) if generator**d == field(mark))
    eta = root**twist
    delta = [teich(d, p, n) for d in range(1, p)]
    b = []
    for i in range(m):
        current = field.one()
        for d in delta:
            current *= 1 - eta ** (d * pow(s, i, order) % order)
        b.append(current)
    assert prod(b, start=field.one()) == field(p)
    U = field.one()
    for factor in b:
        U = U**s * factor
    j = next(i for i in range(m) if pow(s, i, order) == q % order)
    C = field.one()
    for factor in b[:j]:
        C = C**s * factor
    k = (s**m - 1) // order
    value = U ** (((q - s**j) // order) % (size - 1)) * C ** (k % (size - 1))
    return next(c for c in range(order) if eta ** (c * pow(s, j, order) % order) == value)


def principal_frobenius(p, n, t):
    norm = (t**p - 1) // (t - 1)
    total = 0
    for prime, multiplicity in factorint(norm).items():
        q = int(prime)
        assert q != p and q % p == 1 and pow(t, p, q) == 1 and t % q != 1
        total += multiplicity * frobenius(p, n, q, t % q)
    return total % p**n


def check_principal_values():
    cases = [(5, 2), (7, 2), (11, 2), (5, 3)]
    for p, n in cases:
        modulus = p**n
        base = p if p != 11 else 2
        unit_log = local_log(p, base, n)
        assert unit_log % p
        unit = principal_frobenius(p, n, base) * pow(unit_log, -1, modulus) % modulus
        assert unit % p == 1
        tests = [-3, -2, 2, 3, p] if (p, n) != (11, 2) else [-3, -2, 2, 3]
        for t in tests:
            expected = unit * local_log(p, t, n) % modulus
            assert principal_frobenius(p, n, t) == expected, (p, n, t, expected)
        print("principal ideals", p, n, "coordinate unit", unit, "arguments", tests)


def split_value(p, q):
    """Two independently interpretable factors in (3), as exponents to base z."""
    order = p * p
    assert isprime(q) and (q - 1) % order == 0 and pow(p, (q - 1) // p, q) == 1
    for a in count(2):
        theta = pow(a, (q - 1) // order, q)
        if pow(theta, p, q) != 1:
            break
    z = pow(theta, p, q)
    delta = [teich(d, p, 2) for d in range(1, p)]

    def product_at(root):
        F = 1
        for i in range(p - 1):
            b = 1
            for d in delta:
                b = b * (1 - pow(root, d * (1 + p * i) % order, q)) % q
            F = F * pow(b, p - 1 - i, q) % q
        return pow(F, (q - 1) // p, q)

    bare = pow(p, (q - 1) // order, q)
    correction = product_at(theta)
    assert correction == product_at(pow(theta, 1 + p, q))
    values = {pow(z, d, q): d for d in range(p)}
    return z, values[bare], values[correction], values[bare * correction % q]


def find_split_examples():
    p = 37
    found = {}
    for k in count(2, 2):
        q = 1 + 3 * p**2 * k
        if not isprime(q) or pow(p, (q - 1) // p, q) != 1:
            continue
        bare = pow(p, (q - 1) // p**2, q)
        if bare == 1 and "bare trivial" in found:
            continue
        if bare != 1 and "tower trivial" in found:
            continue
        z, ordinary, correction, tower = split_value(p, q)
        if ordinary == 0 and tower:
            found["bare trivial"] = (q, z, ordinary, correction, tower)
        if ordinary and tower == 0:
            found["tower trivial"] = (q, z, ordinary, correction, tower)
        if len(found) == 2:
            break
    for kind, row in found.items():
        q, z, _, _, tower = row
        assert frobenius(p, 2, q, z) == p * tower
        print("different split tests", kind, row)


def check_marked_local_points():
    p, h = 37, 3
    seen = set()
    for k in count(2, 2):
        q = 1 + 3 * p**2 * k
        if not isprime(q) or pow(p, (q - 1) // p, q) != 1:
            continue
        z0, _, _, tower = split_value(p, q)
        key = bool(tower)
        if key in seen:
            continue
        for j in range(1, p):
            z = pow(z0, j, q)
            if pow(1 - z, (q - 1) // p, q) != 1:
                continue
            mark_digit = tower * pow(j, -1, p) % p
            assert frobenius(p, 2, q, z) == p * mark_digit
            for e in (1, 2):
                uniform = q ** (p * e)
                modulus = uniform * q
                zlift = pow(z, uniform, modulus)
                c = p**h
                f = c * q**e
                d = -c * zlift * (1 + uniform * pow(p, -1, modulus)) % modulus
                assert (pow(d, p, modulus) + c**p + f**p) % modulus == 0
                assert (d + zlift * c) % uniform == 0 and (d + zlift * c) % modulus != 0
                for x in (d + c, f + c, p * (d + f)):
                    assert pow(x, (q - 1) // p, q) == 1
            seen.add(key)
            print("marked local points", q, z, mark_digit, "multiplicities", (1, 2))
            break
        if len(seen) == 2:
            return


def orbit(p, z):
    pending = [z]
    seen = set()
    while pending:
        a = pending.pop()
        if a not in seen:
            seen.add(a)
            pending.extend([(1 - a) % p, pow(a, -1, p)])
    return seen


def first_case_depths(p):
    depths = {}
    quotients = [(pow(j, p - 1, p * p) - 1) // p for j in range(1, p)]
    inverses = [pow(j, -1, p) for j in range(1, p)]
    for r in range(2, p - 1):
        for n in count(1):
            lift = teich(r, p, 2 * n + 1)
            value = local_log(p, lift, n)
            if n == 1:
                powers = [pow(r, j, p) for j in range(1, p)]
                Q = sum(a * b for a, b in zip(quotients, powers))
                L = sum(a * b for a, b in zip(inverses, powers))
                first = Q * pow(1 - r, -1, p) - r * L * pow((1 - r) ** 2, -1, p)
                assert value == first % p
            if value:
                assert value % (p ** (n - 1)) == 0
                depths[r] = n - 1
                break
    bound = max(min(depths[y] for y in orbit(p, z) if y != p - 1)
                for z in range(2, p))
    deep = [(r, d) for r, d in depths.items() if d]
    print("first case", p, "B", bound, "positive individual depths", deep)
    for r in range(2, min(10, p - 1)):
        n = 4
        lift = teich(r, p, 2 * n + 1)
        difference = (local_log(p, lift + p**2, n) - local_log(p, lift, n)) % p**2
        assert difference == p * pow((r - 1) ** 2, -1, p) % p**2
    return bound


def check_second_case_series():
    # Exact integers with the prescribed local valuations; no global FLT point is assumed.
    for p, h in [(5, 3), (7, 4), (11, 3), (37, 3)]:
        a, c = 2, 3 * p**h
        b = p ** (p * h - 1) - a
        precision = 2 * h + 1
        modulus = p**precision
        A = [b * c * pow(a * a, -1, modulus), c * a * pow(b * b, -1, modulus)]
        u = c * c * pow(a * b, -1, modulus) % modulus

        def series(x):
            return sum(teich(j, p, precision) * pow(x, j, modulus)
                       * pow(j, -1, modulus) for j in range(1, precision) if j % p) % modulus

        assert (sum(series(x) for x in A) - series(u)
                + (1 + teich(2, p, precision)) * u) % modulus == 0
        for d in (a, b):
            value = -series(-c * pow(d, -1, modulus)) % modulus
            assert value % p ** (h + 1) == (c * pow(d, -1, modulus)) % p ** (h + 1)
        print("second-case local series", p, h)


def check_cubic_comparison():
    for p, h in [(11, 3), (13, 4), (37, 3), (59, 5)]:
        precision = 3 * h + 1
        modulus = p**precision
        target = p ** (p * h + 2)
        a, c = teich(2, p, p * h + 2), 3 * p**h
        b = (-a - c**p // p * pow(a, 1 - p, target)) % target
        assert (pow(a, p, target) + pow(b, p, target) + c**p) % target == 0
        # p**2 times D(J_a/J_b), using linear polynomials and rational logarithms.
        weighted_side = p * (projected_log(p, a, c, precision)
                             - projected_log(p, b, c, precision))
        norm_side = (p * (rational_log(p, b, precision) - rational_log(p, a, precision))
                     - rational_log(p, a + c, precision) + rational_log(p, b + c, precision))
        joint = (weighted_side + norm_side) % modulus
        expected = (2 * (teich(3, p, precision) - 1) * c**3 * pow(3 * a**3, -1, modulus))
        assert joint == expected % modulus and joint != 0
        assert weighted_side % p ** (h + 1) == c * (pow(a, -1, modulus) - pow(b, -1, modulus)) % p ** (h + 1)
        s = a + b

        def norm_B(f):
            return (s**p + (f + c) ** p) // (s + f + c)

        weighted_B = p * (projected_log(p, s, b + c, precision)
                          - projected_log(p, s, a + c, precision))
        norm_B_ratio = rational_log(p, norm_B(b), precision) - rational_log(p, norm_B(a), precision)
        cofactor = (weighted_B + norm_B_ratio - joint // p) % p ** (h + 1)
        assert cofactor == c * (pow(a, -1, modulus) - pow(b, -1, modulus)) % p ** (h + 1)
        print("joint character on original sides and complementary factors", p, h, 3 * h - 2, h - 1)


def common_norm_primes(p, limit):
    """Enumerate (6f), including the two required p-th power residues."""
    x = fmpz_poly([0, 1])
    phi = fmpz_poly([1] * p)
    first_resultant = abs(int(phi.resultant(2 - (1 + 2 * x) ** p)))
    assert first_resultant % p != 0
    witnesses = []
    for q in range(2 * p + 1, limit + 1, 2 * p):
        split = (q - 1) % p**2 == 0
        if not split and first_resultant % q:
            continue
        if not isprime(q):
            continue
        exponent = (q - 1) // p
        if split and pow(p, exponent, q) != 1:
            continue
        generator = next(root for a in count(2) if (root := pow(a, exponent, q)) != 1)
        roots = [pow(generator, i, q) for i in range(1, p)]
        for z in roots:
            if pow(p * z, exponent, q) != 1:
                continue
            for w in roots if split else (z,):
                A = 1 + pow(z, -1, q) - pow(w, -1, q)
                B = 2 - A
                C = -1 - pow(z, -1, q) - pow(w, -1, q)
                if (pow(A, p, q) + pow(B, p, q) + pow(C, p, q)) % q == 0:
                    assert pow(z * pow(w, -1, q), exponent, q) == 1
                    witnesses.append((q, z, w))
    print("common norm candidates through", limit, p, witnesses)
    return witnesses


def all_exponents_common_norms(limit):
    pairs = 0
    split_pairs = 0
    witnesses = []
    for q in primerange(23, limit + 1):
        for p, v in factorint(q - 1).items():
            if p < 11:
                continue
            pairs += 1
            m = (q - 1) // p
            indicator = pow(p, m, q)
            if v == 1:
                if indicator == 1:
                    continue
                # (pz)^m=1 singles out z, and a p-th-power ratio forces w=z.
                z = pow(indicator, -pow(m, -1, p), q)
                if pow(1 + 2 * pow(z, -1, q), p, q) == 2:
                    witnesses.append((q, p, z, z))
            elif indicator == 1:
                split_pairs += 1
                generator = next(root for a in count(2) if (root := pow(a, m, q)) != 1)
                roots = [pow(generator, i, q) for i in range(1, p)]
                for x in roots:
                    for y in roots:
                        lhs = pow(1+x-y, p, q) + pow(1-x+y, p, q) - pow(1+x+y, p, q)
                        if lhs % q == 0:
                            witnesses.append((q, p, pow(x, -1, q), pow(y, -1, q)))
    assert (pairs, split_pairs, witnesses) == (125747, 162, [(148997, 193, 53073, 53073)])
    q, p, z, _ = witnesses[0]
    x = pow(pow(z, -1, q), q, q*q)
    assert (2 - pow(1 + 2*x, p, q*q)) % (q*q) == 128802 * q
    assert all(int(bernoulli(j).p) % p for j in range(2, p-2, 2))
    print("all exponents, common norms", limit, pairs, split_pairs, witnesses)


if __name__ == "__main__":
    check_principal_values()
    find_split_examples()
    check_marked_local_points()
    for exponent in [11, 13, 17, 19, 23, 37, 59, 67, 101, 157]:
        first_case_depths(exponent)
    check_second_case_series()
    check_cubic_comparison()
    for exponent in [11, 13, 37, 59, 67, 101, 157]:
        assert not common_norm_primes(exponent, 1_000_000)
    all_exponents_common_norms(1_000_000)
