"""Finite checks for the local moment and projective formulas in the companion note."""
from fractions import Fraction
from itertools import combinations
from math import comb

from sympy import primerange, isprime, primitive_root


def tame_unit_log(value, modulus, p, logs):
    return logs[pow(value % modulus, (modulus - 1) // p, modulus)]


def check_local(p, ell):
    modulus = ell**2
    gen = int(primitive_root(ell))
    root = pow(gen, (ell - 1) // p, ell)
    cube = pow(gen, (ell - 1) // 3, ell)
    logs = {pow(root, j, ell): j for j in range(p)}

    def log(value):
        return tame_unit_log(value, ell, p, logs)

    def moments(values):
        return [sum(pow(s, b, p) * n for s, n in values) % p for b in range(9)]

    roots = [pow(root, s, ell) for s in range(p)]
    R0 = p * pow(cube, p - 1, ell) * (2 * pow(cube, p, ell) + 1) * (cube - cube**2)
    root_lift = pow(root, ell, modulus)
    cube_lift = pow(cube, ell, modulus)
    C = moments([(s, log(1 - roots[s])) for s in range(1, p)])
    A = moments([(s, log(1 - cube * roots[s])) for s in range(1, p)])
    Ai = moments([(s, log(1 - cube**2 * roots[s])) for s in range(1, p)])
    J = moments([(s, log(cube + roots[s])) for s in range(1, p)])
    M = [(A[b] - C[b]) % p for b in range(9)]
    M[0] = (M[0] + log(R0)) % p
    assert M[0] == log(3)
    for b in range(1, 9):
        assert Ai[b] == ((-1)**b * A[b]) % p
        assert C[b] == ((-1)**b * C[b]) % p
        assert J[b] == ((pow(2, -b, p) - (-1)**b) * A[b]) % p
        if b % 2 == 0:
            assert 2 * A[b] % p == (pow(3, -b, p) - 1) * C[b] % p

    count = 0
    for h in sorted({0, 1, p // 2, p - 2}):
        # At the positive root the lifted coordinate has distance exactly ell.
        t = (cube_lift * pow(root_lift, h, modulus) + ell) % modulus
        H = (pow(t, 2 * p, modulus) + pow(t, p, modulus) + 1) % modulus
        assert H % ell == 0 and H != 0
        H_unit = log(H // ell)
        terms = []
        for s in range(p):
            z = pow(root_lift, s, modulus)
            num = (t - cube_lift * z) % modulus
            den = (t - cube_lift**2 * z) % modulus
            assert den % ell != 0
            val = int(num % ell == 0)
            assert val == int(s == h)
            terms.append((val, log(num // ell**val) - log(den)))
            if s == h:
                assert (H_unit - terms[-1][1]) % p == log(R0)
        for m in (2, 4, 6, 8):
            val = sum(pow(s, m, p) * x for s, (x, _) in enumerate(terms)) % p
            angular = sum(pow(s, m, p) * y for s, (_, y) in enumerate(terms)) % p
            correction = sum(comb(m, b) * h**(m-b) * M[b] for b in range(m + 1))
            assert val == pow(h, m, p)
            assert angular == (pow(h, m, p) * H_unit - correction) % p
            count += 1
    return count


def det(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e*i-f*h) - b * (d*i-f*g) + c * (d*h-e*g)


def projective(p):
    points = [(t, 1) for t in range(p)] + [(1, 0)]
    veronese = [(x*x % p, y*y % p, (x+y)**2 % p) for x, y in points]
    count = sum(1 for rows in combinations(veronese, 3) if det(rows) % p)
    assert count == comb(p + 1, 3)
    if p == 61:
        roots = [x for x, y in points if (x**6 + 13*y**6 + 47*(x+y)**6) % p == 0]
        assert roots == [13, 47, 49, 50, 55]
    for m in range(2, p - 1, 2):
        axes = [tuple(pow(t, m, p) for t in v)
                for v in ((0, 1, -1), (1, 0, -1), (1, -1, 0))]
        assert det(axes) % p == 2
    return count


def exceptional_primes(r):
    from sympy import Rational, bernoulli, factorint, fraction

    inputs = [abs(fraction(bernoulli(j + 1))[0]) for j in range(1, 2*r, 2)]
    inputs += [2**b - (-1)**b for b in range(1, 2*r)]
    inputs += [3**b - 1 for b in range(2, 2*r, 2)]
    last_sum = bernoulli(2*r + 1, Rational(2, 3)) / (2*r + 1)
    inputs.append(abs(fraction(last_sum)[0]))
    return {q for value in inputs for q in factorint(value) if q >= 59}


def verify_common_prime_projection():
    from sympy import Matrix, Rational, cancel, invert, prod, symbols

    s = symbols("s")
    forms = (1, s, -1-s, 2+s, s-1, -1-2*s)
    cubic = s*s+s+1
    at_cube = Matrix([invert(x, cubic, s) for x in forms])
    u = at_cube.subs(s, 0)
    v = at_cube.diff(s)
    edge_sum = Matrix([1, 1, 1, 0, 0, 0])
    cusp = Matrix([2, 0, 4, 0, 0, 2])
    common = Matrix([0, 0, 0, 1, 1, 1])
    third = Rational(1, 3)
    projection = Matrix([[-third, 0, third, 1, 0, 0],
                         [third, -third, 0, 0, 1, 0],
                         [0, third, -third, 0, 0, 1]])
    constraints = Matrix.hstack(u, v, edge_sum)
    assert constraints.rank() == projection.rank() == 3
    assert projection * constraints == Matrix.zeros(3)
    w = projection * (cusp-common)
    assert w == Matrix([-third]*3)
    ordinary = Matrix([cancel(prod(forms)/x) for x in forms])
    embedding = Matrix([s+2, s-1, -2*s-1])
    cross = w.cross(projection * ordinary)
    assert all(cancel(a - Rational(2, 9)*cubic**2*b) == 0
               for a, b in zip(cross, embedding))
    # Directions and their parametrizations after projection away from w.
    # (X,Y) has slope Y/X, so (0,1) denotes infinity.
    paired = (((1, 0), (1, -2)), ((0, 1), (2, -1)),
              ((1, -1), (1, 1)))
    for left, right in paired:
        for (x, y), (a, b) in ((left, right), (right, left)):
            values = [x, y, -x-y, 2*x+y, y-x, -x-2*y]
            point = Matrix([Rational(1, v) if v else 0 for v in values])
            projected = w.cross(projection * point)
            representative = Matrix([b+2*a, b-a, -2*b-a])
            assert projected != Matrix.zeros(3, 1)
            assert projected.cross(representative) == Matrix.zeros(3, 1)
    for rotated in (Matrix([4, 2, 0, 2, 0, 0]), Matrix([0, 4, 2, 0, 2, 0])):
        assert Matrix.hstack(u, v, rotated-cusp).rank() == 2
    num = 0
    for p in primerange(59, 474):
        if p % 3 != 1:
            continue
        eta = next(x for x in range(2, p) if (x*x+x+1) % p == 0)
        exceptions = {eta, eta*eta % p}
        images = set()
        for x, y in [(1, t) for t in range(p)] + [(0, 1)]:
            if x and y in exceptions:
                continue
            terms = [pow(t, -1, p) if t % p else 0
                     for t in (x, y, -x-y, 2*x+y, y-x, -x-2*y)]
            a, b, c, d, e, f = terms
            # Use 3P and the diagonal direction to avoid fractions.
            row = (-a+c+3*d, a-b+3*e, b-c+3*f)
            out = [(row[2]-row[1]) % p, (row[0]-row[2]) % p,
                   (row[1]-row[0]) % p]
            scalar = next(z for z in out if z)
            key = tuple(z*pow(scalar,-1,p) % p for z in out)
            assert key not in images
            images.add(key)
        assert len(images) == p-1
        num += len(images)
    return num


def verify_projected_triples():
    """Every three nonisotropic columns are independent modulo the cubic plane."""
    from sympy import Matrix, Poly, QQ, ZZ, factorint, ilcm
    from verify_six_weight_one_directions import basis, exceptional, t

    recurrence = Matrix(4, 6, lambda i, j: int(j-i in (0, 1, 2)))
    special = 12 * recurrence * basis.inv() * exceptional
    assert all(x.is_Integer for x in special)
    cubic_column = Matrix([t**i for i in range(4)])
    triples = tuple(combinations(range(4), 3))
    primes_in_certificates = set()
    for selected in combinations(range(6), 3):
        block = special[:, selected]
        from math import gcd
        common = gcd(*(int(block[rows, :].det()) for rows in triples))
        assert common != 0
        assert set(factorint(common)) <= {2, 3}
    for left, right in combinations(range(6), 2):
        block = Matrix.hstack(special[:, left], special[:, right], cubic_column)
        minors = [Poly(block[rows, :].det(), t, domain=ZZ) for rows in triples]
        minors = [f for f in minors if not f.is_zero]
        rows = []
        for polynomial in minors:
            content, primitive = polynomial.primitive()
            primes_in_certificates.update(factorint(content))
            rows.append(primitive.to_field())
        g = rows[0]
        certificate = [Poly(1, t, domain=QQ)]
        for polynomial in rows[1:]:
            a, b, g = g.gcdex(polynomial)
            certificate = [a*c for c in certificate] + [b]
            if g.degree() == 0:
                break
        assert sum(c*f for c, f in zip(certificate, rows)) == 1
        denominator = ilcm(1, *(c.clear_denoms()[0] for c in certificate))
        primes_in_certificates.update(factorint(denominator))
    assert primes_in_certificates == {2, 3, 5, 23}
    return len(list(combinations(range(6), 3))) + len(list(combinations(range(6), 2)))


def verify_five_direction_hyperplanes():
    from sympy import Matrix, Poly, discriminant, factorint, resultant
    from verify_reciprocal_phase_rows_and_the_third_digit import F, wild, t
    from verify_six_weight_one_directions import basis, exceptional

    recurrence = Matrix(4, 6, lambda i, j: int(j-i in (0, 1, 2)))
    exact = 12*recurrence*basis.inv()*exceptional
    target = recurrence*basis.inv()*Matrix([0, -2, 2, -1, -1, 1])
    assert 6*target == Matrix([2, -1, -1, 2])
    cusp = [Matrix(x) for x in ((4, 2, 0, 2, 0, 0), (0, 4, 2, 0, 2, 0),
                                (2, 0, 4, 0, 0, 2))]
    for (i, j), expected in zip(combinations(range(3), 2),
                                (12*t, 12*t*(t+1), -12*(t+1))):
        block = Matrix.hstack(wild/F-cusp[i], wild/F-cusp[j])
        assert (F*block[[0, 2], :].det()-expected).cancel() == 0
    q1, q2, q3 = 8*t*t+5*t+5, 5*t*t+5*t+8, 8*t*t+11*t+8
    forms = [(t-1)*(t+2)*(2*t+1), (t+2)**3, (2*t+1)**3, (t-1)**3,
             (t+2)*q1, (2*t+1)*q2, (t-1)*q3]
    sets = [(0, 1, 2), (0, 3), (1, 5), (2, 4), (0, 4, 5), (1, 3, 4), (2, 3, 5)]
    pairs = set()
    for f, indices in zip(forms, sets):
        coefficients = Matrix([Poly(f, t).nth(i) for i in range(4)])
        assert (coefficients.T*target)[0] == 0
        values = list(coefficients.T*exact)
        assert tuple(i for i, x in enumerate(values) if not x) == indices
        assert set(abs(x) for x in values if x) <= {18, 27, 54}
        for i, j in combinations(indices, 2):
            assert (i, j) not in pairs
            pairs.add((i, j))
    assert len(pairs) == 15
    for quadratic in (q1, q2, q3):
        assert discriminant(quadratic, t) == -135
        special_and_iso = t*(t+1)*(t+2)*(t-1)*(2*t+1)*(t*t+t+1)
        assert set(factorint(abs(resultant(quadratic, special_and_iso, t)))) <= {2, 3, 5}
    return len(pairs)


def main():
    print(f"Classified special pairs: {verify_five_direction_hyperplanes()}")
    print(f"Projected-triple symbolic certificates: {verify_projected_triples()}")
    projection_count = verify_common_prime_projection()
    print(f"Distinct nonisotropic projections: {projection_count}")
    assert exceptional_primes(5) == {1847}
    assert exceptional_primes(7) == {61, 73, 419, 683, 691, 2731, 16519}
    samples = (59, 61, 67, 71, 73)
    triples = sum(projective(p) for p in samples)
    local = 0
    for p in samples:
        primes = [q for k in range(1, 100) if isprime(q := 3*p*k + 1)][:5]
        for ell in primes:
            local += check_local(p, ell)
    values = {2: Fraction(-1, 81), 4: Fraction(1, 243),
              6: Fraction(-7, 2187), 8: Fraction(809, 177147)}
    sums = 0
    for p in primerange(59, 2200):
        sign = 1 if p % 3 == 1 else -1
        for m, value in values.items():
            residue = value.numerator * pow(value.denominator, -1, p) % p
            assert sum(pow(i, m, p) for i in range(1, p//3 + 1)) % p == sign * residue % p
            sums += 1
    print(f"Independent projective triples: {triples}")
    print(f"Local angular-component and valuation checks: {local}")
    print(f"One-third character sum checks: {sums}")


if __name__ == "__main__":
    main()

