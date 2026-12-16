"""Independent finite-ring checks of the two ray-tower manuscripts."""

from math import gcd

from sympy import isprime, primerange, primitive_root


def valuation(value, p):
    if not value:
        return float("inf")
    order = 0
    while value % p == 0:
        value //= p
        order += 1
    return order


def teich_powers(p, precision, weight):
    modulus = p**precision
    g = int(primitive_root(p))
    lift = pow(g, p ** (precision - 1), modulus)
    step = pow(lift, weight, modulus)
    table = [0] * p
    index = value = 1
    for _ in range(p - 1):
        table[index] = value
        index = index * g % p
        value = value * step % modulus
    return table


class CyclotomicAlgebra:
    """(Z/p^k)[alpha,zeta]/(alpha^2-s*alpha+1,Phi_p(zeta))."""

    def __init__(self, p, precision, trace):
        self.p = p
        self.modulus = p**precision
        self.trace = trace
        self.one = [(1, 0)] + [(0, 0)] * (p - 2)

    def multiply(self, left, right):
        p, modulus, s = self.p, self.modulus, self.trace
        rational = [0] * p
        alpha = [0] * p
        for u, (a, b) in enumerate(left):
            for v, (c, d) in enumerate(right):
                j = (u + v) % p
                rational[j] += a*c - b*d
                alpha[j] += a*d + b*c + s*b*d
        return [((r-rational[-1]) % modulus, (h-alpha[-1]) % modulus)
                for r, h in zip(rational[:-1], alpha[:-1])]

    def power(self, elt, exponent):
        result = self.one
        while exponent:
            if exponent % 2:
                result = self.multiply(result, elt)
            elt = self.multiply(elt, elt)
            exponent //= 2
        return result


def direct_local_log(a, b, p, s, precision):
    """Raise the actual algebraic number to p(p^2-1), then sum log(1+z)."""
    extra = CyclotomicAlgebra(p, precision + 1, s)
    beta = [(a, 0), (0, -b)] + [(0, 0)] * (p - 3)
    power = extra.power(beta, p * (p*p - 1))
    power[0] = (power[0][0] - 1, power[0][1])
    assert all(r % p == h % p == 0 for r, h in power)
    divided = [(r // p, h // p) for r, h in power]
    ring = CyclotomicAlgebra(p, precision, s)
    modulus = ring.modulus
    weights = teich_powers(p, precision, 2)
    log = 0
    term = ring.one
    for m in range(1, 2*(precision+1) + 1):
        term = ring.multiply(term, divided)
        d = valuation(m, p)
        exponent = m - 1 - d
        if exponent >= precision:
            continue
        projection = sum(pair[1]*weights[j] for j, pair in enumerate(term))
        scale = (-1)**(m+1) * p**exponent * pow(m // p**d, -1, modulus)
        log = (log + scale*projection) % modulus
    return log * pow(p*p - 1, -1, modulus) % modulus


def check_local_coordinates():
    rows = differences = 0
    for p in (5, 7, 11, 13):
        for s in (-1, 0, 1):
            for b in range(1, p):
                q = 1 - s*b + b*b
                if q % p:
                    actual = direct_local_log(1, b, p, s, 2)
                    assert actual % p == -b*(1-b*b)*pow(q, -2, p) % p
                    rows += 1
            for h in (1, 2, 3):
                n = p**h
                for a, b, lead in ((1, n, -1), (n, 1, 1),
                                    (1, -1+n, 2*pow(2+s, -2, p)),
                                    (1, 1-n, -2*pow(2-s, -2, p))):
                    actual = direct_local_log(a, b, p, s, h+1)
                    assert actual % n == 0 and actual // n % p == lead % p
                    rows += 1
                # The integers have the requisite local depths, with no global
                # Fermat assumption in the finite-ring logarithm.
                b = -1 + p**(p*h - 1)
                left = direct_local_log(b, n, p, s, 2*h+1)
                right = direct_local_log(n, 1, p, s, 2*h+1)
                assert (left-right + 4*s*n*n) % (p*n*n) == 0
                differences += 1
    return rows, differences


def check_characters():
    chars = 0
    eps = (0, 1, 0, -1)
    for p in primerange(5, 250):
        modulus = p**4
        for weight in range(2, p-2, 2):
            table = teich_powers(p, 5, -weight)
            raw = sum(a * eps[a % 4] * table[a % p] for a in range(1, 4*p))
            assert raw % p == 0
            lhs = (raw // p) * pow(4, -1, modulus)
            short = sum(table[1:p//4 + 1])
            assert (lhs + 2*eps[p % 4]*table[4]*short) % modulus == 0
            chars += 1
    examples = {}
    for p in (149, 241, 205129):
        table = teich_powers(p, 2, -2)
        examples[p] = tuple(divmod(sum(table[1:p//d+1]) % (p*p), p)
                            for d in (3, 4))
    return chars, examples


def cyclic_product(x, xi, p, ell):
    prod = z = 1
    for j in range(1, p):
        z = z * xi % ell
        prod = prod * pow(1-x*z, j, ell) % ell
    return prod


def check_gaussian_generators():
    examples = ((149, 47421337, 5, 5957992, 268135, 26530142),
                (241, 425152921, 11, 189568921, 2327692, 211449017))
    for p, ell, g, a, c, expected in examples:
        assert isprime(ell) and (ell-1) % (4*p*p) == 0 and primitive_root(ell) == g
        exponent = (ell-1)//p
        xi, i = pow(g, exponent, ell), pow(g, (ell-1)//4, ell)
        assert i*xi % ell == a and pow(2, exponent, ell) == 1
        assert (pow(a, p, ell) + 1 + pow(c, p, ell)) % ell == 0
        assert pow(a, 2*p, ell) == ell-1
        symbol = pow(cyclic_product(-i, xi, p, ell), exponent, ell)
        assert symbol == expected != 1 and pow(symbol, p, ell) == 1
        # Compute the same symbol additively, one factor at a time.
        logs = {pow(xi, k, ell): k for k in range(p)}
        total = sum(j*logs[pow(1+i*pow(xi, j, ell), exponent, ell)]
                    for j in range(1, p))
        assert pow(xi, total % p, ell) == symbol
    return len(examples)


def check_primes_of_the_norms():
    markings = translations = 0
    for p in (5, 7, 11, 13, 17, 29):
        for d, s in ((3, -1), (6, 1), (4, 0)):
            for ell in (next(k*d*p+1 for k in range(start, start+200)
                             if isprime(k*d*p+1)) for start in (1, 30)):
                gen = int(primitive_root(ell))
                power = (ell-1)//p
                xi = pow(gen, power, ell)
                for orientation in (1, -1):
                    alpha = pow(gen, orientation*((ell-1)//d), ell)
                    x = -alpha
                    base = pow(cyclic_product(x, xi, p, ell), power, ell)
                    prod = pow(1-pow(x, p, ell), power, ell)
                    assert prod
                    for j in range(p):
                        value = pow(cyclic_product(x*pow(xi, j, ell), xi, p, ell),
                                    power, ell)
                        assert value == base * pow(prod, -j, ell) % ell
                        translations += 1
                for depth in (1, 2, 3):
                    modulus = ell**(depth+1)
                    lift = pow(gen, ell**depth, modulus)
                    alpha = pow(lift, (ell-1)//d, modulus)
                    xi = pow(lift, power, modulus)
                    for k in range(1, p):
                        a = (alpha*pow(xi, k, modulus) + ell**depth) % modulus
                        x = pow(a, p, modulus)
                        assert valuation((x*x-s*x+1) % modulus, ell) == depth
                        marked = [(v, j) for v in (1, -1) for j in range(p)
                                  if (a - pow(alpha, v, ell)*pow(xi, j, ell)) % ell == 0]
                        assert marked == [(1, k)]
                        assert valuation((a-alpha*pow(xi, k, modulus)) % modulus,
                                         ell) == depth
                        markings += 1
    return markings, translations


def check_directions_and_intersections():
    count = cross = 0
    for p in primerange(5, 300):
        weights = teich_powers(p, 1, -2)
        labels = set()
        for t in [(1, r, (-1-r) % p) for r in range(p)] + [(0, 1, p-1)]:
            a, b, c = (weights[u] for u in t)
            assert (a, b, c) not in labels
            labels.add((a, b, c))
            if all(t):
                assert ((a*b+b*c+c*a)**2 - 4*a*b*c*(a+b+c)) % p == 0
            else:
                assert sorted((a, b, c)) == [0, 1, 1]
            count += 1
        for x in range(1, p-1):
            y, z = 1, -1-x
            pairs = ((x, y), (y, z), (z, x))
            values = [(a*a-a*b+b*b, a*a+b*b) for a, b in pairs]
            v = x*x+x+1
            for j, (w, h) in enumerate(values):
                assert gcd(v, w) == gcd(v, h) == gcd(w, h) == 1
                for k, (ww, hh) in enumerate(values):
                    if j != k:
                        assert 7 % gcd(w, ww) == 5 % gcd(h, hh) == 0
                        assert 13 % gcd(w, hh) == 0
            cross += 1
    return count, cross


def check_characteristic_zero_arc():
    checks = 0
    for p in primerange(5, 90):
        g = int(primitive_root(p))
        logs = {pow(g, j, p): j for j in range(p - 1)}
        # A nonzero determinant at this split prime certifies the
        # characteristic-zero determinant. Change reduction if necessary.
        trial = 10**9 // (p - 1)
        for _ in range(2000):
            q = trial*(p-1) + 1
            trial += 1
            if not isprime(q):
                continue
            root = pow(int(primitive_root(q)), (q-1)//(p-1), q)
            weights = [0] + [pow(root, -2*logs[x], q) for x in range(1, p)]
            points = [(weights[t], weights[(-1-t) % p]) for t in range(p)]
            # The point at infinity is (0,1,1), so parallel segments of
            # slope one must be excluded along with collinear affine triples.
            valid = True
            for j, (x, y) in enumerate(points):
                slopes = set()
                for xx, yy in points[j+1:]:
                    slope = None if x == xx else (yy-y)*pow(xx-x, -1, q) % q
                    if slope == 1 or slope in slopes:
                        valid = False
                        break
                    slopes.add(slope)
                if not valid:
                    break
            if valid:
                checks += (p+1)*p*(p-1)//6
                break
        else:
            raise AssertionError(f"no reduction certified the arc for p={p}")
    return checks


def check_three_directions(limit):
    triples = two_digit_collisions = 0
    exceptional = []
    for p in primerange(5, limit+1):
        cube = p**3
        roots = teich_powers(p, 3, -2)
        differences = {}
        two_digits = set()
        for t in range(p):
            delta = (roots[t] - roots[(t+1) % p]) % cube
            if delta in differences:
                exceptional.append((p, t, differences[delta]))
            differences[delta] = t
            two_digits.add(delta % (p*p))
        two_digit_collisions += len(two_digits) < p
        if len(differences) == p:
            triples += 1
    return triples, two_digit_collisions, exceptional


if __name__ == "__main__":
    print("local valuations and side differences:", check_local_coordinates())
    print("conductor-4p character checks; (quotient,remainder) for thirds,quarters:",
          check_characters())
    print("ordinary Gaussian class generators:", check_gaussian_generators())
    print("prime markings with multiplicity; translation identities:",
          check_primes_of_the_norms())
    print("directions; pairwise gcd checks:", check_directions_and_intersections())
    print("characteristic-zero triples certified by reduction:",
          check_characteristic_zero_arc())
    print("primes with three directions up to 10000; primes with two-digit collisions; exceptions:",
          check_three_directions(10000))
