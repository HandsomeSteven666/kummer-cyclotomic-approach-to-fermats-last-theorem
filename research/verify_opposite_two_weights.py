"""Exact modular checks for the opposite phases and the exponent 547."""

from math import comb, gcd

from sympy import bernoulli, isprime, n_order, primerange, primitive_root


def test_cubic():
    cases = 0
    for p in primerange(11, 400):
        if n_order(2, p) % 2:
            continue
        n = p - 1
        for d in range(4, n, 2):
            c = (pow(2, d, p)-1) % p
            if not c:
                continue
            v = (pow(2, d-2, p)-1) % p
            correction = (d-2)*comb(d, 2)*v*pow(v-1, -1, p)
            cubic = (correction-comb(d, 3))*c % p
            assert cubic == comb(d, 3)*c*(pow(2, d-1, p)-1)*pow(v-1, -1, p) % p
            assert cubic
            for k in range(2, n, 2):
                t = (k-d) % n
                if t and n//gcd(t, n) >= 3 and (2*t+2) % n == 0:
                    assert 3*t % n not in (0, t, 2*t % n)
            cases += 1
    return cases


def quadratic_example():
    p, d, k = 53, 38, 12
    def profile(j, s, i):
        return ((pow(2, j, p)-1)*pow(i-s, j, p)-pow(i, j, p)) % p
    for i in range(1, p):
        rows = []
        for b in range(1, p):
            sign = pow(b, (p-1)//2, p)
            s = 1 if sign == 1 else 2
            rows.append((pow(b, d, p)*profile(d, s, i)
                         + pow(b, k, p)*profile(k, s, i)) % p)
        spectrum = {j for j in range(p-1) if
                    sum(v*pow(b, -j, p) for b, v in enumerate(rows, 1)) % p}
        assert spectrum <= {k, d}
    assert ((1+2)**2 - 2*(1**2+2**2)) % p != 0


def double_weight_primes():
    numerators = {j: int(bernoulli(j).p) for j in range(2, 998, 2)}
    exponents = []
    odd_order = []
    for p in primerange(7, 1000):
        weights = [j for j, b in numerators.items() if j < p-1 and b % p == 0]
        if len(weights) != 2:
            continue
        if n_order(2, p) % 2:
            odd_order.append((p, weights))
        else:
            assert all(pow(2, j, p) != 1 for j in weights)
            assert weights[1]-weights[0] != (p-1)//2
            exponents.append((p, tuple(weights)))
    assert odd_order == [(631, [80, 226])]
    return exponents


def check_547():
    p, q = 547, 763613
    assert isprime(q) and isprime(p)
    e = (q-1)//p
    z = pow(int(primitive_root(q)), e, q)
    assert (z, e, pow(2, e, q)) == (7379, 1396, 1)
    symbols = []
    for k in (270, 486):
        unit = 1
        for i in range(1, p):
            unit = unit*pow(1-pow(z, i, q), pow(i, -k, p), q) % q
        symbols.append(pow(unit, e, q))
    assert symbols == [388033, 224395]
    assert (pow(2, p-1, p*p)-1)//p == 255
    # Invert T=(r+z)/(1+rz) on the projective line. None denotes infinity.
    generator = int(primitive_root(q))
    powers = {pow(generator, p*j, q) for j in range(e)}
    def inverse_mobius(t):
        return None if (t*z-1) % q == 0 else (z-t)*pow(t*z-1, -1, q) % q
    candidates = {inverse_mobius(t) for t in powers} | {-z % q, -pow(z, -1, q) % q}
    assert len(candidates) == 1398
    w = z*z % q
    def accepted(r):
        num, den = (1, w) if r is None else ((r+w) % q, (1+r*w) % q)
        return not num or not den or num*pow(den, -1, q) % q in powers
    assert {r for r in candidates if accepted(r)} == {1, q-1}
    return symbols


def collision_table(p, weights):
    """Test both scalar projections on pairs of the same index sum."""
    n = p-1
    powers = [[pow(i, k, p) for i in range(p)] for k in weights]
    def row(j, s):
        coeff = (pow(2, weights[j], p)-1) % p
        return [(coeff*powers[j][(i-s) % p]-powers[j][i]) % p for i in range(p)]
    largest_center = 0
    failures = []
    for s, t in [(0, 0), (0, 1)]+[(1, t) for t in range(p)]:
        left, right = row(0, s), row(1, t)
        if len(set(zip(left[1:], right[1:]))) < n:
            continue
        hit = False
        for center in range(p):
            seen = set()
            for i in range(1, p):
                j = (center-i) % p
                if j < i:
                    continue
                key = ((left[i]+left[j]) % p, (right[i]+right[j]) % p)
                if key in seen:
                    hit = True
                    break
                seen.add(key)
            if hit:
                largest_center = max(largest_center, center)
                break
        if not hit:
            failures.append((s, t))
    return largest_center, failures


def phase_filter(p, weights, depth=8):
    """Nonconstant top-phase candidates consistent with the first trace rows."""
    from flint import nmod_mat

    n = p-1
    generator = int(primitive_root(p))
    k, l = weights
    index = gcd(l-k, n)
    survivors = []
    tested = 0
    for d in range(2, n, 2):
        if pow(2, d, p) == 1 or (pow(2, d, p) != 2 and d not in weights):
            continue
        # The coefficient of T^(d-1) gives the two exponents in the phase.
        if d <= 2:
            continue
        candidates = [(0, 1), (1, 0)]+[(1, pow(generator, j, p)) for j in range(index)]
        for a, b in candidates:
            if (not a or d == k) and (not b or d == l):
                continue
            tested += 1
            columns = list(range(d, max(0, d-depth)-1, -2))
            columns = [j for j in columns if j > 0]
            rows = []
            for t in range(d-1, max(0, d-depth-1), -1):
                if t == 0:
                    break
                modes = {}
                for col, j in enumerate(columns):
                    if j < t:
                        continue
                    m = j-t
                    for h in range(m+1):
                        freq = (j+(m-h)*(k-d)+h*(l-d)) % n
                        if freq in weights:
                            continue
                        value = ((pow(2, j, p)-1)*comb(j, m)*(-1)**m
                                 *comb(m, h)*pow(a, m-h, p)*pow(b, h, p))
                        if m == 0:
                            value -= 1
                        modes.setdefault(freq, [0]*len(columns))[col] += value
                rows.extend(modes.values())
            if not rows:
                survivors.append((d, a, b))
                continue
            system = nmod_mat([[v % p for v in row] for row in rows], p)
            tail = nmod_mat(len(rows), len(columns)-1,
                            [v % p for row in rows for v in row[1:]], p)
            if system.rank() == tail.rank():
                survivors.append((d, a, b))
            if p == 631:
                # Independent test in values: eliminate the two permitted
                # characters by interpolation at 1 and a primitive root.
                points = [1, generator]+[v for v in range(2, 34) if v != generator]
                den = pow(pow(generator, l, p)-pow(generator, k, p), -1, p)
                evaluations = []
                for t in range(d-1, max(0, d-depth-1), -1):
                    if t <= 0:
                        break
                    block = []
                    for v in points:
                        s = (a*pow(v, k-d, p)+b*pow(v, l-d, p)) % p
                        block.append([0 if j < t else pow(v, j, p)*(
                            (pow(2, j, p)-1)*comb(j, t)*pow(-s, j-t, p)-int(j == t)
                        ) % p for j in columns])
                    high = [(v-pow(generator, k, p)*u)*den % p
                            for u, v in zip(*block[:2])]
                    for v, actual in zip(points[2:], block[2:]):
                        evaluations.append([(w-(u-h)*pow(v, k, p)-h*pow(v, l, p)) % p
                                            for w, u, h in zip(actual, block[0], high)])
                full = nmod_mat(evaluations, p)
                truncated = nmod_mat(len(evaluations), len(columns)-1,
                                     [v for row in evaluations for v in row[1:]], p)
                assert full.rank() > truncated.rank()
    return tested, survivors


if __name__ == "__main__":
    print("Nonzero cubic coefficients:", test_cubic())
    quadratic_example()
    exponents = double_weight_primes()
    print("Double-weight exponents:", exponents)
    for p, weights in exponents:
        center, failures = collision_table(p, weights)
        assert not failures, (p, failures)
        print(p, "last center needed", center)
    exceptional_weights = (80, 226)
    assert [j for j in range(2, 630, 2) if int(bernoulli(j).p) % 631 == 0] == list(exceptional_weights)
    assert phase_filter(631, exceptional_weights) == (30, [])
    assert collision_table(631, exceptional_weights) == (86, [])
    print("631: 30 nonconstant profiles excluded; last center needed 86")
    print("Symbols at 547:", check_547())
