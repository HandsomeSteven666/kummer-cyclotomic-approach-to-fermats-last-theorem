"""Check the two-centre formulas, residue-field normalizations, and six-root sieve."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, prod

from flint import fmpz_poly, fq_default_ctx, nmod_poly
from sympy import factorint, primerange, isprime, primitive_root


def bernoulli_numbers(n):
    numbers = [Fraction(1)]
    for k in range(1, n + 1):
        numbers.append(-sum(comb(k + 1, j) * b for j, b in enumerate(numbers))
                       / (k + 1))
    return numbers


def bernoulli_weights(numbers, p):
    return {k: b.numerator * pow(b.denominator, -1, p) % p
            for k, b in enumerate(numbers[:p - 2]) if k >= 2 and k % 2 == 0}


def verify_formulas(p, x, y, px, py, at_x, at_y, weights):
    delta = (y - x) % p
    derivative_difference = secant_remainder = 0
    for k, b in weights.items():
        scale = pow(2, k, p)
        derivative_difference += (
            2 * (scale - 1) * b * pow(delta, k - 1, p) * (at_x[k] + at_y[k]))
        secant_remainder += (
            b * pow(delta, k, p) * (scale * at_x[k] + (scale - 2) * at_y[k]))
    assert (at_y[1] - at_x[1] - derivative_difference) % p == 0
    assert (py - px - delta * at_x[1] - secant_remainder) % p == 0


def verify_monomial_basis(numbers):
    tested = 0
    for p in (7, 11, 13, 17, 37, 59, 67, 101, 157):
        weights = bernoulli_weights(numbers, p)
        for x, y in ((0, 1), (3, p - 2), (p - 1, 1), (2, 2)):
            for degree in range(p - 1):
                def row(z):
                    return [comb(degree, k) * pow(z, degree - k, p) % p
                            if k <= degree else 0 for k in range(p - 1)]

                at_x, at_y = row(x), row(y)
                verify_formulas(p, x, y, at_x[0], at_y[0], at_x, at_y, weights)
                tested += 1
    return tested


def verify_integer_symbol_and_ranks(numbers):
    # P=5T^3-3T^5 has zero slopes at 0 and 1, P(1)-P(0)=2,
    # and all its even Taylor coefficients at the outer centre 0 vanish.
    directions = 0
    for p in (7, 11, 13, 17, 37, 59, 67, 101, 157):
        weights = bernoulli_weights(numbers, p)
        def f(t):
            return sum(2 * b * (5 * comb(3, k) - 3 * comb(5, k)) * pow(t, k, p)
                       for k, b in weights.items()) % p
        assert f(1) == f(2) == -4 % p
        if p < 13:
            continue
        for x in range(p):
            z, y = 1, (-1 - x) % p  # common scaling normalizes z to 1
            centres = {x, y, z}
            if 0 in centres or len(centres) < 3:
                continue
            d, other = z - x, z - y
            nodes = [t * t % p for t in (d, 2 * d, other, 2 * other)]
            assert (len(set(nodes)) == 4) == (4 not in (x, y))
            if len(set(nodes)) != 4:
                continue
            w0, *rest = nodes
            matrix = [[weights[2*j] * (w**j - w0**j) for j in (1, 2, 3)]
                      for w in rest]
            (a, b, c), (d1, e, f1), (g, h, i) = matrix
            det = a*(e*i-f1*h) - b*(d1*i-f1*g) + c*(d1*h-e*g)
            expected = (prod(weights[k] for k in (2, 4, 6))
                        * prod(v-u for u, v in combinations(nodes, 2)))
            assert det % p == expected % p != 0
            directions += 1
    # At A/B=X a primitive cube root, the residual quintics vanish
    # over the integers. Check coefficient equality, not only modular values.
    X = fmpz_poly([0, 1])
    cubic = X**2 + X + 1
    assert (X**5 + X**4 + 1) % cubic == (X**5 + X + 1) % cubic == 0
    return directions


def verify_norm_bound():
    checked = 0
    for e in range(2, 73, 2):
        phi = fmpz_poly.cyclotomic(e)
        for i, j in combinations(range(1, e), 2):
            trinomial = [0] * (j + 1)
            trinomial[0] = trinomial[i] = trinomial[j] = 1
            norm = abs(int(phi.resultant(fmpz_poly(trinomial))))
            assert (norm == 0) == (3 * i == e and 3 * j == 2 * e)
            assert norm <= 2 ** (e // 2)
            checked += 1
    return checked


def verify_exponent_1637():
    p = 1637
    assert isprime(p)
    denominators = [1]
    for i in range(2, p - 1):
        denominators.append(denominators[-1] * pow(i, -1, p) % p)
    coefficients = nmod_poly(denominators, p).inverse_series_trunc(p - 2)
    assert [k for k in range(2, p - 1, 2) if not coefficients[k]] == [718]
    modulus = p*p
    squares = [a*a % modulus for a in range(1, p)]
    powers = [1] * (p - 1)
    for k in range(2, p - 1, 2):
        powers = [a*b % modulus for a, b in zip(powers, squares)]
        # Faulhaber gives sum_{a=1}^{p-1} a^k = p B_k modulo p^2.
        bernoulli = int(coefficients[k]) * pow(denominators[k-1], -1, p) % p
        assert sum(powers) % modulus == p * bernoulli
    for e, divisor in zip(range(2, 32, 2),
                         (5, 3, 11, 7, 3, 5, 13, 3, 79, 29, 3, 101, 31, 3, 67)):
        assert 1 < divisor < e*p+1 and (e*p + 1) % divisor == 0
    assert 2**15 < 30*p and 2**16 > 32*p
    for e, expected_x, expected_h in ((38, [], (1029, 1055)),
                                      (48, [23154, 55422], (1015, 1062))):
        ell = e*p + 1
        assert pow(5, ell-1, ell) == 1 and isprime(ell)
        assert all(pow(5, (ell-1)//q, ell) != 1 for q in set(factorint(ell-1)))
        subgroup = {pow(5, p*j, ell) for j in range(e)}
        xs = sorted(x for x in subgroup if (-1-x) % ell in subgroup)
        assert xs == expected_x and all((x*x+x+1) % ell == 0 for x in xs)
        xi = pow(5, e, ell)
        powers = [pow(xi, i, ell) for i in range(p)]
        logs = {v: i for i, v in enumerate(powers)}
        symbols = [logs[pow(2-powers[i]-powers[-i], e, ell)] for i in range(1, (p+1)//2)]
        h = tuple(sum(pow(i, -k, p)*s for i, s in enumerate(symbols, 1)) % p
                  for k in (2, 718))
        assert h == expected_h
    assert (pow(2, p-1, p*p)-1)//p == 29


def fourier_coefficients(values, p):
    assert sum(values) % p == 0
    return [values[0]] + [
        -sum(values[i] * pow(i, -k, p) for i in range(1, p)) % p
        for k in range(1, p - 1)]


def verify_residue_field(ell, degree, p, numbers):
    """Build the actual finite field, including characteristics 3 and nonsplit primes."""
    field = fq_default_ctx(ell, degree, 'w')
    size = ell ** degree - 1
    factors = tuple(factorint(size))
    generator = next(g for coeffs in product(range(ell), repeat=degree)
                     if (g := field(list(coeffs))) != field.zero()
                     and all(g ** (size // q) != field.one() for q in factors))
    xi = generator ** (size // p)
    powers = [xi ** i for i in range(p)]
    logarithm = {tuple(value.to_list()): i for i, value in enumerate(powers)}

    def symbol(z):
        return logarithm[tuple((z ** (size // p)).to_list())]

    tau = symbol(xi)
    assert tau == size // p % p
    rho = generator ** (size // 3) if size % 3 == 0 else field.one()
    weights = bernoulli_weights(numbers, p)
    values = [symbol(rho + v) for v in powers]
    rows = [fourier_coefficients(values[x:] + values[:x], p) for x in range(p)]
    for x, y in product(range(p), repeat=2):
        verify_formulas(p, x, y, values[x], values[y], rows[x], rows[y], weights)
    for m in range(p):
        raw = [symbol(generator * (rho * powers[m] + z)) for z in powers]
        assert raw == [(symbol(generator) + m * tau + values[(i - m) % p]) % p
                       for i in range(p)]
        assert fourier_coefficients(raw, p)[1:] == rows[-m % p][1:]
    # Two possible second-case outer centres must have the same slope.
    possible = [x for x, row in enumerate(rows)
                if all(row[k] == 0 for k, b in weights.items() if b)]
    assert len({rows[x][1] for x in possible}) <= 1
    return p * p


def canonical_point(point, ell):
    return min(tuple(x * pow(perm[0], -1, ell) % ell for x in perm)
               for perm in permutations(point))


def six_root_sieve(p, ell, full_check):
    g = int(primitive_root(ell))
    roots = [pow(g, p * j, ell) for j in range(6)]
    candidates = []
    for eta in (roots[2], roots[4]):
        s = (1 + 2 * eta) % ell
        assert s * s % ell == ell - 3
        u = pow(s, p, ell)
        if (u * u - u + 1) % ell == 0 and (pow(2 - s, p, ell) + u - 1) % ell == 0:
            candidates.append((s, -1, 2 - s))
    assert len(candidates) <= 1
    if pow(3, 2 * p, ell) == 1:
        assert not candidates

    if full_check:
        exhaustive = set()
        for b, c in product(roots, repeat=2):
            point = tuple(z % ell for z in (1 - b + c, 1 + b - c, -1 + b + c))
            if 0 in point or sum(pow(z, p, ell) for z in point) % ell:
                continue
            a0, b0, c0 = point
            if (a0 * a0 - b0 * c0) % ell == (b0 * b0 - c0 * a0) % ell == 0:
                continue
            exhaustive.add(canonical_point(point, ell))
        assert exhaustive == {canonical_point(point, ell) for point in candidates}
    if not candidates:
        return None, None

    point = candidates[0]
    xi = pow(g, 6, ell)
    powers = [1]
    for _ in range(1, p):
        powers.append(powers[-1] * xi % ell)
    logarithm = {v: i for i, v in enumerate(powers)}
    inverses = [0] + [pow(i, -1, p) for i in range(1, p)]
    t = []
    for a, b in zip(point, point[1:] + point[:1]):
        # xi^psi(u)=u^6, and (p-1)^(-1)=-1 in F_p.
        slope = -sum(inverses[i] * logarithm[pow((a + powers[i] * b) % ell, 6, ell)]
                     for i in range(1, p))
        if p <= 500:
            value = 1
            for i in range(1, p):
                value = value * pow(a + powers[i]*b, -inverses[i] % p, ell) % ell
            assert pow(value, 6, ell) == powers[slope % p]
        t.append(slope * pow(6, -1, p) % p)
    cyclic = (len(set(t)) == 3 and all((v * (1 - u) - 1) % p == 0
                                         for u, v in zip(t, t[1:] + t[:1])))
    return point[0], (t, cyclic)


def main():
    numbers = bernoulli_numbers(157)
    assert bernoulli_weights(numbers, 37)[32] == 0
    print("monomial/centre tests:", verify_monomial_basis(numbers))
    print("four-node directions with rank three on circular units:",
          verify_integer_symbol_and_ranks(numbers))
    print("integer trinomial norms:", verify_norm_bound())
    verify_exponent_1637()
    print("1637: irregular weight 718, both external certificates verified")
    fields = [(3, 3, 13), (7, 3, 19), (43, 1, 7), (79, 1, 13),
              (223, 1, 37), (883, 1, 7)]
    tested = sum(verify_residue_field(*field, numbers) for field in fields)
    assert (883 - 1) // 7 % 7 == 0
    print("actual finite-field centre pairs:", tested)
    pairs = survivors = 0
    slope_survivors = []
    examples = []
    for p in primerange(7, 20001):
        ell = 6 * p + 1
        if not isprime(ell):
            continue
        pairs += 1
        s, result = six_root_sieve(p, ell, full_check=True)
        if result is not None:
            survivors += 1
            t, cyclic = result
            if len(examples) < 5:
                examples.append((p, ell, s, t))
            if cyclic:
                slope_survivors.append((p, ell, s, t))
    print("p<=20000, prime pairs, after (9), after cyclic slopes:",
          pairs, survivors, len(slope_survivors))
    print("first arithmetic survivors with independently read t:", examples)
    print("cyclic slope survivors:", slope_survivors)


if __name__ == "__main__":
    main()
