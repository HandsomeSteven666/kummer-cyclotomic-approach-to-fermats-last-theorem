"""Check the two group actions, finite moments, and the local ramification digit."""

from fractions import Fraction
from math import comb, gcd, isqrt


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


def mul(a, b, p):
    """Product of truncated power series with the same precision."""
    out = [0] * len(a)
    for i, x in enumerate(a):
        if x:
            for j in range(len(a) - i):
                out[i + j] += x * b[j]
    return [x % p for x in out]


def power(a, n, p):
    out = [1] + [0] * (len(a) - 1)
    while n:
        if n & 1:
            out = mul(out, a, p)
        a = mul(a, a, p)
        n //= 2
    return out


def inverse(a, p):
    c = pow(a[0], -1, p)
    out = [c]
    for i in range(1, len(a)):
        out.append(-c * sum(a[j] * out[i-j] for j in range(1, i+1)) % p)
    return out


def group_identity(p):
    # Each individual orbit has s=1+Z and gamma^h acts by (1+Z)^u.
    log = [0] + [(-1)**(i+1) * pow(i, -1, p) % p for i in range(1, p)]
    logs = [power(log, i, p) for i in range(p)]
    count = 0
    for u in range(1, p):
        shift = [0] + [comb(u, i) % p if i <= u else 0 for i in range(1, p)]
        for k in range(p):
            value = mul(logs[p-1-k], power(shift, k, p), p)
            assert value == [0]*(p-1) + [pow(u, k, p)]
            assert not any(mul(value, shift, p))
            count += 1
    return count


def norm_labels(p, d):
    # Check both traces as products of the actual linear factors in a split field.
    h = p**d
    n = p*p*h
    q = next(c*n + 1 for c in range(1, 10000) if prime(c*n + 1))
    xi = next(x for a in range(2, q) if pow((x := pow(a, (q-1)//n, q)), n//p, q) != 1)
    zeta = pow(xi, n//p, q)
    theta = next(a for a in range(2, q) if pow(a, n, q) != 1)
    rho, r = pow(theta, p, q), pow(theta, p*h, q)
    checks = 0
    for a in range(1, p):
        u = pow(a, n//p, n)
        assert u % p == a and pow(u, p-1, n) == 1
        total = 1
        for k in range(h):
            label = u * pow(1+p, k, n) % n
            base = theta * pow(xi, label, q) % q
            block = 1
            for i in range(p):
                block = block * (1-base*pow(zeta, i, q)) % q
            assert block == (1-rho*pow(xi, p*label, q)) % q
            total = total * block % q
        assert total == (1-r*pow(zeta, a, q)) % q
        assert pow(1+p, h, n) == 1+p*h
        checks += h + 1
    return checks


def moments(p, y):
    terms = [pow(y, a, p) for a in range(1, p)]
    result = []
    for _ in range(p-1):
        result.append(sum(terms) % p)
        terms = [a * x % p for a, x in enumerate(terms, 1)]
    return result


def moment_checks(p):
    # Build the cumulant polynomials by differentiating in the original parameter.
    coeff = [0, 1]
    cumulants = {1: coeff}
    for w in range(2, p-1):
        updated = [0] * (len(coeff) + 1)
        for i, value in enumerate(coeff[1:], 1):
            updated[i] += i * value
            updated[i+1] -= i * value
        coeff = [x % p for x in updated]
        cumulants[w] = coeff
    finite_log_zeros = 0
    for y in range(2, p):
        sums = moments(p, y)
        parameter = y * pow(y-1, -1, p) % p
        for w in range(2, p-1):
            value = 0
            for x in reversed(cumulants[w]):
                value = (value*parameter + x) % p
            assert (value*(1-y) + sums[w-1]) % p == 0
        g = (p-1)//2
        for i in range(1, g+1):
            assert any(sums[i:2*i])
        if sums[p-2] == 0:
            finite_log_zeros += 1
            lengths = []
            for i in range(g+1):
                first = next(m for m in range(max(1, i), p-2) if sums[m])
                lengths.append(p-first)
            assert sum(lengths) >= (p*p-1)//4+p-1
    return p-2, finite_log_zeros


def second_rank(p, irregular):
    last = sorted({w-1 for w in range(2, p, 2) if w not in irregular})
    by_weight = sum(p - next(m for m in last if m >= i) for i in range(p-1))
    runs = []
    previous = -1
    for w in sorted(irregular):
        if w == previous+2:
            runs[-1] += 1
        else:
            runs.append(1)
        previous = w
    assert by_weight == (p*p-1)//2-2*sum(b*(b+1) for b in runs)
    return by_weight


def bernoulli_indices(p):
    b = [Fraction(1)]
    for n in range(1, p-2):
        b.append(-sum(comb(n+1, i)*a for i, a in enumerate(b)) / (n+1))
    return {w for w in range(2, p-2, 2) if b[w].numerator % p == 0}


def conductor_digit(p, d):
    # Compute the multiplicative differences directly in the T basis.
    # (1-X^i)/(-T) has constant coefficient i, even for negative labels
    # represented modulo n, since the precision is below n-1.
    P = p**(d+1)
    n = p*P
    m = p-2
    depth = m*(P-1)
    precision = depth+1
    assert precision < (p-1)*P and gcd(depth, p) == 1
    values = {}

    def factor(i):
        i %= n
        if i not in values:
            values[i] = [comb(i, j) % p if j <= i else 0
                         for j in range(1, precision+1)]
        return values[i]

    units = []
    for k in range(m+1):
        value = [1]+[0]*depth
        for a in range(1, p):
            u = pow(a, P, n)
            top = factor(k*P+u)
            bottom = factor(k*P-u)
            quotient = mul(top, inverse(bottom, p), p)
            c = pow((p-1)*a, -1, p)
            value = mul(value, power(quotient, c, p), p)
        units.append(value)
    for _ in range(m):
        units = [mul(right, inverse(left, p), p) for left, right in zip(units, units[1:])]
    assert units == [[1]+[0]*(depth-1)+[p-1]]
    assert p*P-depth+1 == 2*P+p-1
    return depth, 2*P+p-1


def circular_correction(p, d):
    """Check Y^(2h-1) C through actual cyclotomic units at a split prime."""
    h = p**d
    n = p*p*h
    q = next(c*n+1 for c in range(1, 10000)
             if prime(c*n+1) and pow(p, c*p*h, c*n+1) != 1)
    xi = next(x for a in range(2, q) if pow((x := pow(a, (q-1)//n, q)), n//p, q) != 1)
    zeta = pow(xi, p*h, q)
    labels = [(pow(a, p*h, n), pow((p-1)*a, -1, p)) for a in range(1, p)]
    m = p-2
    conjugates = []
    for turn in range(2*h+1):
        x = pow(xi, pow(1+p, turn, n), q)
        value = 1
        for k in range(m+1):
            shift = pow(zeta, k, q)
            for u, coeff in labels:
                numerator = (1-shift*pow(x, u, q)) % q
                denominator = (1-shift*pow(x, -u, q)) % q
                unit = numerator*pow(denominator, -1, q) % q
                exponent = coeff * (-1)**(m-k) * comb(m, k)
                value = value*pow(unit, exponent, q) % q
        conjugates.append(pow(value, (q-1)//p, q))
    for _ in range(2*h-1):
        conjugates = [b*pow(a, -1, q) % q for a, b in zip(conjugates, conjugates[1:])]
    expected = pow(pow(p, (q-1)//p, q), 2*pow(p-1, -1, p), q)
    assert expected != 1 and conjugates == [expected, expected]
    return q


def quintic_norm_example():
    # Integral arithmetic in Q(zeta_25); the displayed elements are in its
    # degree-five subfield. Each polynomial uses exponents 0,...,19.
    def reduce_poly(c):
        for i in range(5):
            for j in range(i, 20, 5):
                c[j] -= c[20+i]
        return c[:20]

    def monomial(i):
        c = [0]*25
        c[i % 25] = 1
        return reduce_poly(c)

    def times(a, b):
        c = [0]*25
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    c[(i+j) % 25] += x*y
        return reduce_poly(c)

    one = monomial(0)

    def expn(a, n):
        answer = one
        for _ in range(n):
            answer = times(answer, a)
        return answer

    def gamma(a):
        c = [0]*25
        for i, x in enumerate(a):
            c[6*i % 25] += x
        return reduce_poly(c)

    def norm(a):
        value = one
        for _ in range(5):
            value = times(value, a)
            a = gamma(a)
        assert not any(value[1:])
        return value[0]

    delta = (1, 7, 18, 24)
    periods = [list(map(sum, zip(*(monomial(6**i*u) for u in delta)))) for i in range(4)]

    def in_periods(v):
        return [sum(a*b for a, b in zip(v, column)) for column in zip(one, *periods)]

    alpha = in_periods((2, 0, -2, -1, -1))
    beta = in_periods((-181, 151, -227, -235, -26))
    assert norm(alpha) == 101 and norm(beta) == 415039062601
    u = [-x for x in times(alpha, beta)]
    ab = -101*415039062601
    uniformizer = one
    for j in delta:
        factor = [a-b for a, b in zip(one, monomial(j))]
        uniformizer = times(uniformizer, factor)
    assert norm(uniformizer) == 5 and norm(u) == ab
    z, conjugate = one, u
    for k in range(5):
        z = times(z, expn(conjugate, k))
        conjugate = gamma(conjugate)
    assert [ab*x for x in gamma(z)] == times(z, expn(u, 5))
    # z*(pi^5/5)^b is a fifth power locally if its precision-seven class
    # agrees with (c0+c1*pi)^5; principal units of depth seven have fifth roots.
    for b in range(5):
        numerator = times(z, expn(uniformizer, 5*b))
        for c0 in range(1, 5):
            for c1 in range(5):
                candidate = [c0*s+c1*t for s, t in zip(one, uniformizer)]
                difference = [a-5**b*x for a, x in zip(numerator, expn(candidate, 5))]
                if norm(difference) % 5**(7+5*b) == 0:
                    return b, c0, c1
    raise AssertionError("no local fifth root for the corrected norm representative")


def check_tame_coordinates():
    a, q = 101, 415039062601
    assert prime(a) and prime(q) and q-a == 68*5**14
    defect = q**5-a**5
    unit, rem = divmod(defect, 5**15)
    assert rem == 0 and unit % 25 == 18 and pow(unit, 4, 25) == 1
    assert defect % 11 == 2 and {pow(i, 5, 11) for i in range(11)} == {0, 1, 10}
    assert [(pow(l, 4, 125)-1)//25 for l in (a, q)] == [1, 1]
    # Both blocks have prescribed difference -1 and satisfy the sole norm row.
    vector = [[-k % 5 for k in range(5)] for _ in (a, q)]
    assert sum(sum(row) for row in vector) % 5 == 0
    assert all((row[(k+1) % 5]-row[k]) % 5 == 4 for row in vector for k in range(5))
    # A basis of the norm kernel is e_i-e_9. Reduce the ratio line in this basis.
    basis = [[int(j == i)-int(j == 9) for j in range(10)] for i in range(9)]
    relation = [1]*5+[-1]*5
    assert [sum(relation[i]*basis[i][j] for i in range(9)) % 5
            for j in range(10)] == [x % 5 for x in relation]
    assert sum(relation) == 0 and relation[0] % 5
    # Take the quotient by eliminating the leading pivot; the eight remaining
    # vectors still have their eight distinct pivots in coordinates 1 through 8.
    assert [v[1:9] for v in basis[1:]] == [[int(i == j) for i in range(8)]
                                            for j in range(8)]
    for ell, w, pole in ((a, 1, False), (q, -1, True)):
        xi = next(x for g in range(2, ell)
                  if pow((x := pow(g, (ell-1)//25, ell)), 5, ell) != 1)
        zeta = pow(xi, 5, ell)
        xi_exp = 2 if pole else 0
        y1 = pow(xi, xi_exp-1, ell)*pow(zeta, 3, ell) % ell
        indices = {pow(zeta, k, ell): k for k in range(5)}
        positions = []
        for k in range(5):
            conjugate = pow(xi, 6**k, ell)
            phase = conjugate*y1*pow(conjugate, -xi_exp, ell) % ell
            positions.append(-w*indices[phase] % 5)
        assert all((positions[(k+1) % 5]-positions[k]) % 5 == 4 for k in range(5))
    return a, q


def main():
    groups = sum(group_identity(p) for p in (5, 7, 11, 13, 17, 19))
    traces = sum(norm_labels(p, d) for p, d in
                 ((5, 0), (5, 1), (5, 2), (7, 0), (7, 1), (11, 0), (13, 0)))
    rows = [moment_checks(p) for p in range(5, 128) if prime(p)]
    indices = bernoulli_indices(37)
    assert indices == {32} and second_rank(37, indices) == 680
    assert (37**2-1)//4+37-1 == 378
    for p in (7, 11, 13, 17, 19):
        # Include synthetic runs of adjacent irregular indices, apart from B_2.
        weights = list(range(4, p-2, 2))
        for mask in range(1 << len(weights)):
            second_rank(p, {w for i, w in enumerate(weights) if mask >> i & 1})
    conductors = [(p, d, *conductor_digit(p, d)) for p, d in
                  ((5, 0), (5, 1), (7, 0), (11, 0), (13, 0))]
    corrections = [(p, d, circular_correction(p, d)) for p, d in
                   ((5, 0), (5, 1), (5, 2), (7, 0), (7, 1), (11, 0))]
    print("Group-ring equalities:", groups, "finite-field norm checks:", traces)
    print("Slopes:", sum(n for n, _ in rows), "finite-log zeros:", sum(z for _, z in rows))
    print("p=37 rank bounds: 378 and 680")
    print("p, d, unit depth, conductor:", conductors)
    print("p, d, split prime for the circular correction:", corrections)
    print("Rational local control and tame rank 8:", check_tame_coordinates())
    root_digits = quintic_norm_example()
    assert root_digits == (4, 1, 4)
    print("Quintic norm correction and local root digits:", root_digits)


if __name__ == "__main__":
    main()
