"""Recover regular circular-unit coefficients on actual projective Fermat residues."""

from functools import lru_cache
from itertools import product
from math import comb, gcd

from flint import fmpq, fmpz_poly, nmod_mat, nmod_poly
from sympy import factorint, isprime, primitive_root


def irregular_indices(p):
    # x/(exp(x)-1) gives an independent finite-field Bernoulli recurrence.
    factorial = [1]
    for j in range(1, p):
        factorial.append(factorial[-1] * j % p)
    den = nmod_poly([pow(factorial[j+1], -1, p) for j in range(p-2)], p)
    series = den.inverse_series_trunc(p-2)
    irregular = []
    for k in range(2, p - 1, 2):
        num = factorial[k] * int(series[k]) % p
        assert num == mod_rational(fmpq.bernoulli(k), p)
        if num == 0:
            irregular.append(k)
    return irregular


def mod_rational(value, p):
    return int(value.p) * pow(int(value.q), -1, p) % p


def internal_coefficients(p, weights):
    """Cumulants from t(1-t)d/dt, with coefficient k/B_k."""
    needed = set(weights)
    out = {t: [] for t in range(p)}
    coefficients = [0, 1]
    for k in range(1, max(weights) + 1):
        if k in needed:
            factor = k * pow(mod_rational(fmpq.bernoulli(k), p), -1, p) % p
            for t in out:
                value = 0
                for c in reversed(coefficients):
                    value = (value * t + c) % p
                out[t].append(factor * value % p)
        derivative = [j * coefficients[j] % p for j in range(1, len(coefficients))]
        coefficients = [0] + derivative + [0]
        for j, c in enumerate(derivative):
            coefficients[j + 2] = (coefficients[j + 2] - c) % p
    return {t: tuple(row) for t, row in out.items()}


class ResidueTable:
    def __init__(self, p, ell, weights):
        assert isprime(p) and isprime(ell) and (ell - 1) % p == 0
        self.p, self.ell = p, ell
        g = (p - 1) // 2
        base = int(primitive_root(ell))
        self.xi = pow(base, (ell - 1) // p, ell)
        self.logs = [-1] * ell
        v = 1
        for k in range(ell - 1):
            self.logs[v] = k % p
            v = v * base % ell
        assert v == 1 and self.logs[self.xi] == (ell - 1) // p % p
        self.norms = [(2 - pow(self.xi, i, ell) - pow(self.xi, -i, ell)) % ell
                      for i in range(1, g + 1)]
        assert len(set(self.norms)) == g and 0 not in self.norms
        self.fourier = {k: tuple(pow(i, -k, p) for i in range(1, g + 1))
                        for k in range(2, p - 1, 2)}
        self.unit = {k: sum(x * self.logs[v] for x, v in zip(row, self.norms)) % p
                     for k, row in self.fourier.items()}
        self.weights = tuple(weights)
        self.H = tuple(self.unit[k] for k in self.weights)
        self.zero = (0,) * len(self.weights)

    @lru_cache(maxsize=None)
    def read_y(self, y):
        p, ell = self.p, self.ell
        values = [self.logs[(1 - y * z) % ell] for z in self.norms]
        if -1 in values:
            index = values.index(-1)
            assert values.count(-1) == 1
            # Product over all labels is an exact pth power at a Fermat point.
            values[index] = -(sum(values) + 1) % p
        return tuple(sum(a*b for a, b in zip(self.fourier[k], values)) % p
                     for k in self.weights)

    def read(self, a, b):
        ell = self.ell
        if (a + b) % ell == 0:
            assert a % ell and b % ell
            return self.H
        return self.read_y(a * b * pow((a + b) % ell, -2, ell) % ell)

    def check_specializations(self):
        p, ell = self.p, self.ell
        for y, multiplier in [
            (0, lambda k: 0),
            (pow(4, -1, ell), lambda k: 2**k - 1),
            (pow(3, -1, ell), lambda k: (3**k - 1) // 2),
            (pow(2, -1, ell), lambda k: (4**k - 2**k) // 2),
            (1, lambda k: (2**k - 1) * (3**k - 1) // 2),
        ]:
            assert self.read_y(y) == tuple(multiplier(k) * self.unit[k] % p
                                           for k in self.weights)
        # At a missing label, finite-field unit logarithms satisfy the translated row.
        even = {s: self.logs[self.norms[min(s, p-s) - 1]] for s in range(1, p)}
        even[0] = -sum(even.values()) % p
        for m in range(1, (p + 1) // 2):
            row = [((even[(i+m) % p] + even[(i-m) % p]) * pow(2, -1, p) - even[m]) % p
                   for i in range(1, (p + 1) // 2)]
            expected = tuple(sum(a*b for a, b in zip(self.fourier[k], row)) % p
                             for k in self.weights)
            assert expected == self.read(-pow(self.xi, m, ell), 1)


def fermat_points(p, ell):
    """Projective representatives (a:1:c) and (1:0:c)."""
    roots = {}
    for x in range(ell):
        roots.setdefault(pow(x, p, ell), []).append(x)
    for a in range(ell):
        for c in roots.get((-1 - pow(a, p, ell)) % ell, ()):
            yield a, 1, c
    for c in roots[ell - 1]:
        yield 1, 0, c


def first_patterns(table):
    p = table.p
    rows = internal_coefficients(p, table.weights)

    def observed(a, b):
        t = b * pow((a + b) % p, -1, p) % p
        return tuple(h*c % p for h, c in zip(table.H, rows[t]))

    return {(observed(a, 1), observed(1, -a-1), observed(-a-1, a))
            for a in range(1, p - 1)}


def sieve(p, ell, weights=(2, 4), verify=True):
    table = ResidueTable(p, ell, weights)
    if verify:
        table.check_specializations()
    first = first_patterns(table)
    single = [{tuple(edge[j] for edge in row) for row in first}
              for j in range(len(weights))]
    projected = [0] * len(weights)
    second = (table.H, table.zero, table.zero)
    counts = dict(points=0, nonzero=0, first=0, second=0, second_nonzero_c=0,
                  second_off_high=0)
    for a, b, c in fermat_points(p, ell):
        rows = table.read(a, b), table.read(b, c), table.read(c, a)
        counts["points"] += 1
        counts["nonzero"] += bool(a*b*c)
        counts["first"] += rows in first
        for j, allowed in enumerate(single):
            projected[j] += (rows[0][j], rows[1][j], rows[2][j]) in allowed
        if rows == second:
            counts["second"] += 1
            counts["second_nonzero_c"] += c != 0
            counts["second_off_high"] += c != 0 or (a+b) % ell != 0
    table.read_y.cache_clear()
    counts["first_by_weight"] = tuple(projected)
    return counts, table.unit


def orbit_certificate(p, ell, weights):
    """Compute unit symbols from powers, and the odd test per pth-power orbit."""
    e = (ell - 1) // p
    base = int(primitive_root(ell))
    xi = pow(base, e, ell)
    powers = [pow(xi, i, ell) for i in range(p)]
    index = {v: i for i, v in enumerate(powers)}

    def symbol(x):
        return index[pow(x, e, ell)]

    # Here the weight sum is formed multiplicatively, before taking a single log.
    unit = {}
    for k in weights:
        v = 1
        for i in range(1, (p + 1) // 2):
            norm = (2 - powers[i] - powers[-i]) % ell
            v = v * pow(norm, pow(i, -k, p), ell) % ell
        unit[k] = symbol(v)

    roots = {}
    for j in range(e):
        r = pow(base, j, ell)
        roots[pow(r, p, ell)] = r
    assert len(roots) == e
    rows = {}
    for x, r in roots.items():
        if (-1-x) % ell not in roots:
            continue
        v = 1
        for i, zeta in enumerate(powers):
            v = v * pow((r + zeta) % ell, i, ell) % ell
        rows[x] = symbol(v)
        # Check the lift r -> xi*r independently by direct additive summation.
        assert rows[x] == sum(i * symbol((xi*r + zeta) % ell)
                              for i, zeta in enumerate(powers)) % p
    admissible = []
    for x in rows:
        z = (-1-x) % ell
        assert rows[x] == rows[pow(z, -1, ell)] == rows[z*pow(x, -1, ell) % ell]
        if rows[x] == 0:
            admissible.append(x)
    return base, xi, unit, rows, admissible


@lru_cache(maxsize=None)
def certify_prime(q):
    """Lucas primality criterion with a verified order for each prime dividing q-1."""
    if q == 2:
        return True
    assert q > 2 and q % 2
    factors = factorint(q-1)
    reconstructed = 1
    for d, exponent in factors.items():
        d = int(d)
        assert certify_prime(d)
        reconstructed *= d**exponent
        assert any(pow(a, q-1, q) == 1 and gcd(pow(a, (q-1)//d, q)-1, q) == 1
                   for a in range(2, q))
    assert reconstructed == q-1
    return True


def low_weight_certificates():
    factors = {
        4: {5: 2, 13: 1},
        6: {7: 4, 13: 2, 463: 2, 541: 1},
        8: {5: 2, 17: 2, 41: 2, 53: 2, 47293: 1, 75012474077: 2},
        10: {11: 10, 31: 2, 61: 2, 139: 6, 6199: 2, 7087261: 1,
             1587172226833751: 2},
        12: {5: 2, 7: 4, 13: 10, 59: 7, 73: 2, 349: 1, 691: 2, 4457: 2,
             78803: 1, 306809: 2, 7797991: 2, 44066547999242840655791099: 2},
    }
    t = fmpz_poly([0, 1])
    v = t
    for k in range(2, 13):
        v = t * (1-t) * v.derivative()
        if k not in factors:
            continue
        a = v // (t*(1-t))
        reciprocal = fmpz_poly(list(reversed(a.coeffs())))
        resultant = abs(int(a.resultant(reciprocal)))
        reconstructed = 1
        for q, exponent in factors[k].items():
            assert certify_prime(q) and pow(2, q-1, q*q) != 1
            reconstructed *= q**exponent
        assert reconstructed == resultant
    exceptions = set()
    for m, n in product((1, 2, 3, 4, 12), repeat=2):
        if m == n == 1:
            continue
        exceptions.update(map(int, factorint(1+m*n*(m+n-3))))
    assert exceptions == {2, 3, 5, 7, 11, 13, 53, 433}
    assert all(pow(2, q-1, q*q) != 1 for q in exceptions if q > 2)
    print("Six coordinate weights and two-edge weight-2 obstruction verified.")


def check_shifted_support():
    # Test the leading-coefficient argument with all possible indicated spectra
    # in these ranges, including ones with adjacent and reflected weights.
    for p in (19, 23, 29):
        weights = list(range(12, p-1, 2))
        for flags in product((False, True), repeat=len(weights)):
            irregular = {k for k, take in zip(weights, flags) if take}
            pivots = sorted(j for j in irregular if j-2 not in irregular or p+1-j not in irregular)
            if not pivots:
                continue
            missing = [h for h in range(2, p-1)
                       if h not in irregular and p-h not in irregular]
            for m in (1, 3):
                matrix = [[comb(j, h) * pow(-m, j-h, p) % p if h <= j else 0
                           for j in pivots] for h in missing]
                assert nmod_mat(matrix, p).rank() == len(pivots)


def cubic_certificates():
    t = fmpz_poly([0, 1])
    phi = t*t + t + 1
    expected = {
        6: {2: 2, 3: 1, 7: 3},
        12: {2: 10, 3: 1, 5: 3, 7: 3, 13: 9},
        18: {2: 2, 3: 12, 7: 3, 19: 15, 37: 6, 73: 3},
        24: {2: 30, 3: 31, 5: 21, 7: 9, 13: 9, 17: 3, 73: 6, 241: 3},
    }
    for e, factors in expected.items():
        a, b = (t**e-1)//phi, ((t+1)**e-1)//phi
        assert a*phi == t**e-1 and b*phi == (t+1)**e-1
        v = abs(int(a.resultant(b)))
        for q, exponent in factors.items():
            assert certify_prime(q) and v % q**exponent == 0
            v //= q**exponent
        assert v == 1
    examples = [(37, 9547, [32], (2, 23), 1),
                (103, 85903, [24], (12, 27), 59),
                (131, 787, [22], (0, 65), 17),
                (467, 2803, [94, 194], (179, 103, 88), 122)]
    for p, ell, spectrum, symbols, q2 in examples:
        assert certify_prime(p) and certify_prime(ell) and irregular_indices(p) == spectrum
        assert (pow(2, p-1, p*p)-1)//p == q2
        weights = [2]+spectrum
        _, _, unit, rows, passes = orbit_certificate(p, ell, weights)
        assert tuple(unit[k] for k in weights) == symbols
        assert len(rows) == 2 and all(x != 1 and pow(x, 3, ell) == 1 for x in rows)
        if p in (37, 103):
            assert len(passes) == 2
            counts, _ = sieve(p, ell)
            assert counts["first"] == 2 and counts["second"] == 1 and counts["second_off_high"] == 0
            regular = [k for k in range(2, p-1, 2) if k not in spectrum]
            internal = internal_coefficients(p, regular)
            for r in range(1, p):
                if r == 1 or pow(r, 3, p) != 1:
                    continue
                u = pow(r+1, -1, p)
                assert internal[u] == tuple(((2**k-1)*(3**k-1)//2) % p for k in regular)
        else:
            assert ell == 6*p+1
        print("cubic branch", p, ell, "unit symbols", symbols, "nonzero orbits passing odd test", len(passes))


def main():
    low_weight_certificates()
    check_shifted_support()
    cubic_certificates()
    for p, ell in [(7, 197), (11, 331), (13, 859), (17, 1021)]:
        table = ResidueTable(p, ell, [p-3])
        table.check_specializations()
        for a, b, c in fermat_points(p, ell):
            assert sum(table.read(u, v)[0] for u, v in [(a, b), (b, c), (c, a)]) % p == table.H[0]
        table.read_y.cache_clear()
        orbit_certificate(p, ell, [])
    print("Three odd rows and the terminal even-weight relation verified.")
    expected_spectra = {59: [44], 157: [62, 110], 491: [292, 336, 338]}
    for p, expected in expected_spectra.items():
        assert irregular_indices(p) == expected
        assert certify_prime(p)
    for p, ell, total, nonzero, singles, symbols in [
            (59, 11447, 10620, 10443, (3, 3), (41, 22, 7)),
            (491, 8839, 483635, 482162, (0, 0), (7, 276, 353, 41, 92))]:
        assert certify_prime(ell)
        weights = [2, 4] + expected_spectra[p]
        counts, unit = sieve(p, ell)
        assert counts == dict(points=total, nonzero=nonzero, first=0, second=1,
                              second_nonzero_c=0, second_off_high=0, first_by_weight=singles)
        assert tuple(unit[k] for k in weights) == symbols
        _, _, independently, rows, passes = orbit_certificate(p, ell, weights)
        assert all(unit[k] == independently[k] for k in weights)
        assert total == 3*p + p*p*len(rows) and len(rows)*p*p == nonzero
        if p == 59:
            assert len(passes) == len(rows) == 3
        print(p, ell, counts, "unit symbols", symbols)
    for ell, base, xi, n, symbols in [(81013, 6, 78188, 2, (106, 150, 0)),
                                     (224197, 5, 49012, 20, (36, 0, 51))]:
        assert certify_prime(ell)
        weights = [2, 62, 110]
        b, root, unit, rows, passes = orbit_certificate(157, ell, weights)
        assert (b, root, len(rows), len(passes)) == (base, xi, n, 0)
        assert tuple(unit[k] for k in weights) == symbols
        assert all(rows.values())
        if ell == 81013:
            assert sorted(rows.values()) == [69, 88]
        print(157, ell, "nonzero orbits", n, "surviving", len(passes), "unit symbols", symbols)


if __name__ == "__main__":
    main()
