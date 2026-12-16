"""Exact checks for the split Jacobi phase and three-coordinate manuscript."""

from flint import fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly, nmod_mat
from sympy import bernoulli, isprime, primerange, primitive_root


def no_carry(p, b):
    return [i for i in range(1, p) if i + b*i % p < p]


def check_weights(p):
    rows = [no_carry(p, b) for b in range(1, p-1)]
    missing = []
    binary = []
    for t in range(1, p-1, 2):
        powers = [0] + [pow(i, -t, p) for i in range(1, p)]
        values = [sum(powers[i] for i in row) % p for row in rows]
        if t > 1:
            u = p-t
            num, den = map(int, bernoulli(u).as_numer_denom())
            scalar = num * pow(u*den, -1, p) % p
            expected = [scalar*(pow(b+1, t, p)-1-pow(b, t, p)) % p
                        for b in range(1, p-1)]
            assert values == expected
            assert any(values) == (num % p != 0)
        else:
            assert any(values)
        if not any(values):
            missing.append(t)
        if values[0] == 0:
            binary.append(t)
    m = (p-1)//2
    assert sum(rows[0]) % p == -pow(8, -1, p) % p
    if p == 31:
        assert (missing, binary) == ([], [11, 21])
    if p == 37:
        assert (missing, binary) == ([5], [5])
    return m*(p-2)


def actual_jacobi_sums():
    p, q, ell = 5, 691, 11
    poly = fmpz_poly([1]*p)
    g = fmpz_poly([-3, 0, -2, 3])
    assert poly.resultant(g) == q and isprime(q) and g(320) % q == 0
    positions = {pow(320, i, q): i for i in range(p)}
    chi = {a: positions[pow(a, (q-1)//p, q)] for a in range(1, q)}

    def conj(poly_value, d):
        coeffs = [0]*p
        for j, coeff in enumerate(poly_value.coeffs()):
            coeffs[d*j % p] += int(coeff)
        return fmpz_poly(coeffs) % poly

    root_logs = {pow(3, i, ell): i for i in range(p)}
    expected = [[1, 3, 2, 4], [3, 4, 1, 2], [1, 3, 2, 4]]
    for b in range(1, p-1):
        counts = [0]*p
        for t in range(2, q):
            counts[(chi[t] + b*chi[(1-t) % q]) % p] += 1
        jacobi = fmpz_poly(counts) % poly
        product = fmpz_poly([1])
        for i in no_carry(p, b):
            product = product * conj(g, pow(i, -1, p)) % poly
        assert (jacobi*conj(product, -1) - conj(jacobi, -1)*product) % poly == 0
        values = [int(jacobi(pow(3, d, ell))) % ell for d in range(1, p)]
        assert [root_logs[a*pow(bval, -1, ell) % ell]
                for a, bval in zip(values, reversed(values))] == expected[b-1]


def cotangent_matrix(p):
    m = (p-1)//2
    inverses = [pow(d, -1, p) for d in range(1, m+1)]
    return [[2*(j*inv % p)-p for inv in inverses] for j in range(1, m+1)]


def class_and_carry(p):
    m = (p-1)//2
    data = cotangent_matrix(p)
    hminus, remainder = divmod(abs(int(fmpz_mat(data).det())), (2*p)**(m-1))
    assert not remainder
    if p in {5, 23, 31, 37, 59}:
        assert hminus == {5: 1, 23: 3, 31: 9, 37: 37, 59: 41241}[p]
    if p == 241:
        ell = 2359873
        assert isprime(ell) and ell % p == 1
        assert hminus % ell == 0 and (hminus//ell) % ell != 0
        reduced = nmod_mat(data, ell)
        assert (reduced.rank(), (reduced.transpose()*reduced).rank()) == (119, 118)
    # Compare coefficients of the odd group-ring elements on the generator u_1.
    column = [data[0][j] for j in range(m)]

    def translate(values, a):
        output = [0]*m
        for j, val in enumerate(values, 1):
            idx = a*j % p
            output[min(idx, p-idx)-1] = val if idx <= m else -val
        return output

    total = [0]*m
    for b in range(1, p-1):
        coeffs = [0]*m
        for i in no_carry(p, b):
            idx = pow(i, -1, p)
            coeffs[min(idx, p-idx)-1] += 1 if idx <= m else -1
        right, left = translate(column, b+1), translate(column, b)
        assert all(p*v == r-l-a for v, r, l, a in zip(coeffs, right, left, column))
        total = [a+bval for a, bval in zip(total, coeffs)]
    assert total == [-v for v in column]
    support = set(no_carry(p, 2))
    moved = {2*i % p for i in support}
    assert len(support ^ moved) == 2*sum(1 for i in range(1, p) if 6*i > p and 4*i < p)


def divided_log(value, ell, depth, digits):
    """Return log(value)/ell**depth for value = 1 mod ell**depth."""
    assert (value-1) % ell**depth == 0
    reduced = (value-1)//ell**depth
    modulus = ell**digits
    answer = 0
    for n in range(1, 2*digits+4):
        unit, valuation = n, 0
        while unit % ell == 0:
            unit //= ell
            valuation += 1
        shift = (n-1)*depth-valuation
        if shift < digits:
            answer += (-1)**(n+1) * ell**shift * pow(reduced, n, modulus) * pow(unit, -1, modulus)
    return answer % modulus


def local_integer_coordinates(p, ell, h):
    """Use an actual ell-adic Fermat point, retaining its x+y to full depth."""
    assert (ell-1) % p == 0
    k = p*h
    digits = 3
    precision = k+digits
    modulus = ell**precision
    small = ell**digits
    period = (ell-1)*ell**(precision-1)
    z = pow(int(primitive_root(ell)), period//p, modulus)
    assert pow(z, p, modulus) == 1 and z % ell != 1
    y, big_z = 1, ell**h
    # The inverse of p on 1+ell Z_ell is all that is needed.
    x = -pow(1-big_z**p, pow(p, -1, ell**(precision-1)), modulus)
    assert (x**p + y**p - big_z**p) % modulus == 0
    s = (x+y) % modulus
    assert s % ell**k == 0 and s % ell**(k+1) != 0
    slope = s*pow(y-x, -1, modulus) % modulus
    rows = cotangent_matrix(p)
    for d in range(1, (p+1)//2):
        zd, zb = pow(z, d, modulus), pow(z, -d, modulus)
        top = -(x+zd*y)*pow(x+zb*y, -1, modulus)*zb % modulus
        cayley = (top-1)*pow(top+1, -1, modulus) % modulus
        cotangent = (zd+1)*pow(zd-1, -1, modulus) % modulus
        assert cayley == slope*cotangent % modulus
        assert p*cotangent % small == sum(
            row[d-1]*(pow(z, j, small)-pow(z, -j, small))
            for j, row in enumerate(rows, 1)) % small
        top_jet = divided_log(top, ell, k, digits)
        assert top_jet == 2*(slope//ell**k)*cotangent % small
        sides = [(c-zd*big_z)*pow(c-zb*big_z, -1, modulus) % modulus for c in (y, x)]
        jets = [divided_log(side, ell, h, digits) for side in sides]
        assert jets[0] % ell == (zb-zd) % ell and jets[1] % ell == (zd-zb) % ell
        joint = divided_log(sides[0]*sides[1] % modulus, ell, 2*h, digits)
        assert joint % ell == (zb**2-zd**2) % ell


def signed_trace_tests(p):
    """Compute the mixed expression before taking its norm-one quotient."""
    ell = next(1+p*p*j for j in range(2, 2000, 2) if isprime(1+p*p*j))
    k = 2
    modulus = ell**(2*k+1)
    w = pow(int(primitive_root(ell)), (ell-1)*ell**(2*k)//(p*p), modulus)
    z = pow(w, p, modulus)
    chi = {d: 1 if pow(d, (p-1)//2, p) == 1 else -1 for d in range(1, p)}
    gauss = sum(chi[d]*pow(z, d, modulus) for d in chi) % modulus
    assert gauss**2 % modulus == ((-1)**((p-1)//2)*p) % modulus
    js = [pow(i, -1, p) for i in no_carry(p, 1)]
    lift = {d: pow(d, p, p*p) for d in chi}
    slopes = {t: sum(pow(i, -t, p) for i in no_carry(p, 1))*(3-pow(3, t, p)) % p
              for t in range(1, p-1, 2)}
    active = [t for t, c in slopes.items() if c]
    assert active
    tuples = [{}, {p-2: 1}, {t: t+1 for t in slopes}]
    if len(active) >= 2:
        t, u = active[:2]
        tuples.append({t: slopes[u], u: -slopes[t]})
    comparisons = 0
    for nu, r in ((0, 0), (1, 0), (1, 2)):
        kappa = (nu-2*r)*sum(js)*pow(2, -1, p) % p
        correction = kappa*((3-lift[3])//p) % p
        sign = chi[-3 % p]**nu
        norm = p**nu
        for coeffs in tuples:
            values = {}
            for d in chi:
                tag = sum(coeff*pow(d*j % p, t, p) for j in js for t, coeff in coeffs.items()) % p
                initial = ((chi[d]*gauss)**nu *
                           pow(w, kappa*lift[d], modulus) * pow(z, tag*pow(2, -1, p), modulus))
                principal = pow(1+ell**k, d if 2*d < p else d-p, modulus)
                values[d] = initial*principal % modulus
            for d in chi:
                assert values[d]*values[-d % p] % modulus == norm % modulus
            for d in chi:
                value = (pow(z, -correction*d, modulus) * pow(values[d], 3, modulus) *
                         pow(values[3*d % p], -1, modulus)) % modulus
                phase = sum(slopes[t]*c*pow(d, t, p) for t, c in coeffs.items()) % p
                assert (value**p-sign*norm**p) % ell**k == 0
                assert (value**2 - norm**2*pow(z, phase, modulus)) % ell**k == 0
                trace = (value-sign*norm)**2 * pow(value, -1, modulus) % modulus
                if not phase:
                    assert (value-sign*norm) % ell**k == 0 and trace % ell**(2*k) == 0
                else:
                    assert trace % ell != 0
                comparisons += 1
    return comparisons


def reciprocal_comparison(p, ell, nu, a):
    """Test (15), including nonsplit test primes 2 and 3, in an unramified ring."""
    k = 2
    modulus = ell**(k+1)
    d0 = pow(2, -1, p)
    roots_order = p*p if a else p
    finite_field = fmpz_mod_poly_ctx(ell)
    step = roots_order//p
    cyclo = finite_field([int(j % step == 0) for j in range((p-1)*step+1)])
    factor = cyclo.factor()[1][0][0]
    ring = fmpz_mod_poly_ctx(modulus)
    defining = ring([int(val) for val in factor.coeffs()])
    root = ring.gen().pow_mod(ell**(factor.degree()*(k+1)), defining)
    xi = root.pow_mod(step, defining)
    assert root.pow_mod(roots_order, defining) == 1 and xi != 1
    lift = {d: pow(d, p, p*p) for d in range(1, p)}
    js = [pow(i, -1, p) for i in no_carry(p, 2)]
    numerator = a*sum(lift[j] for j in js)*(2-lift[d0])
    assert numerator % p == 0
    correction = (numerator//p)*pow(2, -1, p) % p
    weights = [t for t in range(1, p-1, 2) if pow(ell, t-1, p) == 1]
    sign = (-1)**(nu*((p-1)//2))
    for chosen in ([p-2] if p-2 in weights else [], weights, []):
        packet, tags = {}, {}
        for d in lift:
            tags[d] = sum(pow(d*j % p, t, p) for j in js for t in chosen) % p
            half = a*sum(lift[d*j % p] for j in js) % (p*p)
            val = root.pow_mod(half, defining) if a else ring.one()
            packet[d] = sign * val * xi.pow_mod(tags[d], defining) % defining
        for d in lift:
            shifted = d*d0 % p
            twist = xi.pow_mod((-2*correction*d) % p, defining)
            phase = (2*tags[d]-tags[shifted]) % p
            expected = sign*xi.pow_mod(phase, defining) * packet[shifted] % defining
            assert twist * packet[d].pow_mod(2, defining) % defining == expected
            if chosen == [p-2]:
                assert phase == 0
    return 3*(p-1)


if __name__ == "__main__":
    tests = list(primerange(5, 200))
    count = sum(check_weights(p) for p in tests)
    actual_jacobi_sums()
    for p in tests + [241]:
        class_and_carry(p)
    points = [(5, 11), (7, 29), (11, 23), (13, 53), (23, 47), (31, 311), (37, 149)]
    for p, ell in points:
        for h in (1, 2, 3):
            local_integer_coordinates(p, ell, h)
    signs = sum(signed_trace_tests(p) for p, _ in points)
    reciprocal = sum(reciprocal_comparison(*args) for args in
                     [(5, 2, 0, 0), (7, 2, 0, 0), (11, 3, 0, 0), (13, 53, 1, 0),
                      (7, 67, 1, 1), (7, 197, 1, 2), (37, 149, 0, 0)])
    print(f"{count} character coefficients, {len(tests)+1} class and group-ring matrices, "
          f"3 exact Jacobi sums at 691, {3*len(points)} three-coordinate local points, "
          f"{signs} signed trace and {reciprocal} inverse-weight comparisons OK")
