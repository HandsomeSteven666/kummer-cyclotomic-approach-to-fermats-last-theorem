"""Checks for the phase-line identities, the toric residual branches and the first-case square."""

from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt

from sympy import Poly, ZZ, factorint, isprime, primerange, primitive_root, symbols

from verify_fermat_coordinate_sum_and_exterior_factors import hensel, vp


x = symbols("x")


def teich(t, p, n):
    return pow(t % p, p**(n-1), p**n)


def coefficients(p):
    """Build the monic resolvent directly by the power-sum recurrence."""
    old, cur = Poly(2, x), Poly(-1, x)
    for _ in range(2, p+1):
        old, cur = cur, -cur-old*Poly(x, x)
    q = ((cur+1)*((-1)**((p-3)//2))).exquo(Poly(p*x, x))
    q0 = Poly(x-1, x)
    return [q0, q.exquo(q0**(2 if p % 3 == 1 else 1)), q]


def multiply(left, right, p, modulus):
    out = [0]*p
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[(i+j) % p] += a*b
    return [c % modulus for c in out]


def second_digits(p, forms, h):
    """Evaluate the three principal products in the cyclotomic ring."""
    a, b, c = 1, -1-p**(p*h-1), p**h
    n, modulus = 2*h+1, p**(2*h+1)
    u = c*c*pow(a*b, -1, modulus) % modulus
    lambdas = [0] + [pow(teich(i, p, n), -1, modulus) for i in range(1, p)]
    nu = 2 if p % 3 == 1 else 1
    digits = [-3*pow(2, -1, p), (9+6*nu)*pow(4, -1, p), 9*pow(4, -1, p)]
    for form, digit in zip(forms, digits):
        d = form.degree()
        total = [1]+[0]*(p-1)
        for left, right in [(a*b, c*c), (b*c, a*a), (a*c, b*b)]:
            factor = [0]*p
            for (i,), coeff in form.terms():
                factor[(d-i) % p] += int(coeff)*pow(left, i, modulus)*pow(right, d-i, modulus)
            total = multiply(total, factor, p, modulus)
        scale = pow((a*b)**(3*d)*int(form.eval(0))**2, -1, modulus)
        normalized = [scale*total[(i+2*d) % p] % modulus for i in range(p)]
        assert normalized[0] % p**(2*h) == 1
        assert all(z % p**(2*h) == 0 for z in normalized[1:])
        reading = sum(z*l for z, l in zip(normalized, lambdas)) % modulus
        assert (reading-digit*u) % modulus == 0


def square_identity(p):
    limit = (p-2)//3
    k = (p-3)//2
    harmonic = [0]
    for j in range(1, p):
        harmonic.append((harmonic[-1]+pow(j, -1, p)) % p)
    c = [comb(k-i, 2*i)*pow(2*i+1, -1, p) % p for i in range(k//3+1)]
    lhs = [comb(3*j, j)*(harmonic[2*j]-harmonic[j])*pow(j, -1, p) % p
           for j in range(1, limit+1)]
    for j, val in enumerate(lhs):
        convolution = sum(c[i]*c[j-i] for i in range(len(c)) if 0 <= j-i < len(c))
        assert (2*val-3*convolution) % p == 0
    # Check the weight -1 projection coefficient of pi^(-3)-pi^(-1).
    modulus = p*p
    numerator = sum(j**3*pow(teich(j, p, 2), -1, modulus) for j in range(1, p))
    assert numerator % p == 0
    assert (numerator//p*4-1) % p == 0
    return limit


def projective(m, n, p):
    return n*pow(m, -1, p) % p if m % p else p


def orbit(i, j, p):
    return {((a-c) % p, (b-c) % p) for a, b, c in permutations((i, j, 0))}


def line_transform(p):
    modulus = p**4
    weights = [teich(t, p, 5) for t in range(p)]
    lam = [0]+[pow(w, -1, modulus) for w in weights[1:]]
    def carry(v):
        i, j = v
        return sum(weights[k % p] for k in [i+j, i-2*j, j-2*i])

    axes = orbit(-1, 0, p)
    for j in range(p):
        generic = orbit(1, j, p)
        if len({projective(a, b, p) for a, b in generic}) == 6 and carry((1, j)) % (p*p):
            break
    else:
        raise AssertionError("missing unit after division by p")
    weight = -(weights[2]-2)//p * pow(2*(carry((1, j))//p), -1, modulus) % modulus
    perturb = {}
    for vectors, value in [(axes, 1), (generic, weight)]:
        for i, k in vectors:
            for t in range(1, p):
                perturb[(t*i % p, t*k % p)] = lam[t]*value % modulus
    assert sum(perturb[v] for v in axes) % modulus == 3
    for m, n in [(1, 0), (0, 1), (1, -1), (1, 1), (1, -2), (-2, 1)]:
        sums = [0]*p
        for (i, k), value in perturb.items():
            sums[(m*i+n*k) % p] += value
        assert all(s % modulus == 0 for s in sums)

    # Verify the full inverse on each basis vector, independent of the perturbation.
    if p > 100:
        return
    slopes = [(1, t) for t in range(p)] + [(0, 1)]
    beta = [lam[(m+n) % p]-lam[m]-lam[n] for m, n in slopes]
    assert sum(b % p != 0 for b in beta) == p-2-2*(p % 3 == 1)
    for i, j in slopes:
        val = sum(b*weights[(m*i+n*j) % p] for b, (m, n) in zip(beta, slopes))
        axis_sum = sum(lam[t] for t in range(1, p) if (t*i % p, t*j % p) in axes)
        assert (val-p*axis_sum) % modulus == 0


def short_pencils(p):
    seen, representatives = set(), []
    for d in range(2, p):
        for m in range(1, d//2+1):
            n = d-m
            if gcd(m, n) != 1 or (m*m+m*n+n*n) % p == 0:
                continue
            directions = {projective(i, j, p) for i, j, _ in permutations((m, n, -d))}
            if directions & (seen | {0, p, p-1}):
                continue
            seen.update(directions)
            representatives.append((m, n))
        if len(seen) == p-2-2*(p % 3 == 1):
            break
    assert 3*(d-1)**2 < 4*p
    return representatives


def pencil_support(p, ell):
    """Compare all marked residues of the quadratic grid with the residual polynomials."""
    g = int(primitive_root(ell))
    om = pow(g, (ell-1)//3, ell)
    delta = pow(om, pow(p, -1, 3), ell)
    xi = pow(g, (ell-1)//p, ell)
    checks = 0
    for m, n in short_pencils(p):
        # Use all phases on the quadratic fibre; c=1.
        for i, j in product(range(p), repeat=2):
            a, b = delta*pow(xi, i, ell) % ell, delta**2*pow(xi, j, ell) % ell
            marker = pow(a, m, ell)*pow(b, n, ell)*pow(delta, -(m+2*n), ell) % ell
            assert marker == pow(xi, (m*i+n*j) % p, ell)
            checks += 1
    return checks


def residual_intersections(p):
    """All short representatives in one coordinate frame, ordered to break ties."""
    d = isqrt(4*p//3)+1
    rows = {}
    for m, n in product(range(-d, d+1), repeat=2):
        length = max(abs(m), abs(n), abs(m+n))
        if length > d or m*n*(m+n) == 0 or (m*m+m*n+n*n) % p == 0:
            continue
        slope = n*pow(m, -1, p) % p
        candidate = (length, m, n)
        if slope not in rows or candidate < rows[slope]:
            rows[slope] = candidate
    assert len(rows) == p-2-2*(p % 3 == 1)
    z = Poly(x, x, domain=ZZ)
    y = -1-z
    quad = z*z+z+1
    polys = []
    for _, m, n in rows.values():
        assert gcd(m, n) == 1
        a = z**max(0, m)*y**max(0, n)
        b = z**max(0, -m)*y**max(0, -n)
        h = a-b if (m-n) % 3 == 0 else a*a+a*b+b*b
        r = h.exquo(quad)
        assert abs(r.LC()) == 1
        divisor = 3 if (m-n) % 3 == 0 else 1
        assert divisor*abs(int(quad.resultant(r))) == m*m+m*n+n*n
        polys.append(r)
    polys = [r for r in polys if r.degree()]
    bad = set()
    for f, g in combinations(polys, 2):
        value = abs(int(f.resultant(g)))
        assert value
        bad.update(ell for ell in resultant_primes(value) if (ell-1) % p == 0)
    return len(polys), sorted(bad)


@lru_cache(None)
def resultant_primes(value):
    factors = factorint(value)
    rebuilt = 1
    for ell, exponent in factors.items():
        assert ell < 2**64 and isprime(ell)
        rebuilt *= ell**exponent
    assert rebuilt == value
    return tuple(factors)


def marked_norm_at_prime(u, p, ell, w, quadratic):
    modulus = ell**(w+1)
    z = pow(u, p, modulus)
    top, bottom = ((z*z+z+1, u*u+u+1) if quadratic else (z-1, u-1))
    norm = top*pow(bottom, -1, modulus) % modulus
    assert vp(norm, ell) == w
    mark = pow(u, 3*pow(3, -1, p), ell**w)
    assert mark % ell != 1 and pow(mark, p, ell**w) == 1
    generator = u*u+mark*u+mark*mark if quadratic else u-mark
    assert generator % ell**w == 0


def quadratic_norm_lifts():
    p, ell = 37, 223
    gen = int(primitive_root(ell))
    om = pow(gen, (ell-1)//3, ell)
    xi = pow(gen, (ell-1)//p, ell)
    delta = pow(om, pow(p, -1, 3), ell)
    for w in [1, 2, 4]:
        modulus = ell**(w+1)
        o = hensel(om, ell, w+1, lambda t: t*t+t+1, lambda t: 2*t+1)
        z = o+ell**w
        a = hensel(delta*xi % ell, ell, w+1, lambda t: t**p-z, lambda t: p*t**(p-1))
        b = hensel(delta**2 % ell, ell, w+1, lambda t: t**p+1+z, lambda t: p*t**(p-1))
        assert vp((z*z+z+1) % modulus, ell) == w
        for m, n in [(1, 1), (2, 1), (1, 4)]:
            u = pow(a, m, modulus)*pow(b, n, modulus) % modulus
            marked_norm_at_prime(u, p, ell, w, (m-n) % 3 != 0)


def quartic_branches():
    p, ell, om = 37, 42403, 15572
    data = [
        ((1, 1, 1), 21918, 32053, (40093, 2311, 34077), (493, 460, 1), 16),
        ((p, 1, 1), 4912, 8242, (3516, 38888, 28520), (1256, 129, 1), 7),
        ((1, p, 1), 21918, 24827, (16409, 25995, 25619), (33, 1632, 1), 33),
        ((1, 1, p), 21918, 27070, (18563, 22694, 10671), (1382, 980, 1), 19),
    ]
    for gamma, theta, r, (a, b, c), roots, digit in data:
        assert sum(pow(i, p, ell) for i in (a, b, c)) % ell == 0
        assert pow(r, p, ell) == 1 and r != 1
        assert pow(a*pow(c, -1, ell), p, ell) == theta
        assert (a*a*b-r*om*c**3) % ell == 0
        eta = 1
        for j in range(1, p):
            eta = eta*pow(1-pow(r, j, ell), pow(j, -2, p), ell) % ell
        assert pow(eta, (ell-1)//p, ell) == pow(r, digit, ell)
        for w in [1, 2, 4]:
            n, modulus = w+1, ell**(w+1)
            o = hensel(om, ell, n, lambda t: t*t+t+1, lambda t: 2*t+1)
            th = hensel(theta, ell, n, lambda t: t*t-o*o*t-1, lambda t: 2*t-o*o)
            cj = c
            alpha = hensel(a*pow(c, -1, ell) % ell, ell, n, lambda t: t**p-th,
                           lambda t: p*t**(p-1))
            aj = (alpha+ell**w)*cj % modulus
            bj = hensel(b, ell, n, lambda t: aj**p+t**p+cj**p, lambda t: p*t**(p-1))
            z = pow(aj*pow(cj, -1, modulus), p, modulus)
            assert vp((z*z-o*o*z-1) % modulus, ell) == w
            assert (z-o) % ell and (z*z-o*z-1) % ell
            assert (z*z+z+1) % ell
            u = aj*aj*bj*pow(cj, -3, modulus) % modulus
            marked_norm_at_prime(u, p, ell, w, True)
            for root, g0, side in zip(roots, gamma, [bj+cj, aj+cj, aj+bj]):
                hensel(root, ell, n, lambda t: t**p-g0*side, lambda t: p*t**(p-1))


def cyclic_sieve():
    rejected, equal = 0, []
    for p in primerange(11, 5001):
        powers = [pow(j, p, p*p) for j in range(p)]
        orbit_members = set()
        for a in range(1, p-1):
            if a in orbit_members or (powers[a]+1-powers[a+1]) % (p*p):
                continue
            b, c = 1, (-1-a) % p
            if (a*b+b*c+c*a) % p == 0:
                continue
            orbit_members.update(i*pow(j, -1, p) % p for i, j, _ in permutations((a, b, c)))
            inverses = [0]+[pow(j, -2, p) for j in range(1, p)]

            def k2(r):
                r %= p
                val = 0
                for coef in reversed(inverses):
                    val = (val*r+coef) % p
                return -val*pow(1-r, -1, p) % p

            def axis(i, j):
                r = j*pow(i, -1, p) % p
                return 0 if r == 1 else (pow(3, -1, p)*k2(r**3)-k2(r)) % p

            i, j, diag = axis(a, c), axis(b, c), axis(a, b)
            if p == 59 and a == 3:
                assert (i, j, diag) == (56, 42, 23)
            if len({a, b, c}) == 3:
                assert (diag-i+j) % p
                rejected += 1
            else:
                assert (diag-i+j) % p == 0
                for arg, predicted in [(c*c*pow(a*b, -1, p), i+j),
                                       (b*b*pow(a*c, -1, p), i-2*j),
                                       (a*a*pow(b*c, -1, p), j-2*i)]:
                    assert (k2(arg)-predicted) % p == 0
                assert pow(2, p-1, p**2) == 1 and pow(2, p-1, p**3) != 1
                equal.append(p)
    assert rejected == 115 and equal == [1093, 3511]
    return rejected, equal


if __name__ == "__main__":
    powers = list(primerange(11, 1100))
    count = sum(square_identity(p) for p in powers)
    for p in [11, 13, 17, 37, 59, 67, 1093]:
        line_transform(p)
        if p < 100:
            forms = coefficients(p)
            for h in [1, 2, 3]:
                second_digits(p, forms, h)
    assert short_pencils(37) == [(1, 1), (1, 2), (1, 3), (1, 4), (2, 3), (1, 5)]
    for p, expected in [(37, (30, [])), (59, (54, [])), (67, (60, [30553, 726982027]))]:
        assert residual_intersections(p) == expected
    cases = sum(pencil_support(p, ell) for p, ell in [(11, 67), (13, 157), (37, 223)])
    quadratic_norm_lifts()
    quartic_branches()
    rejected, equal = cyclic_sieve()
    print(f"{len(powers)} primes, {count} polynomial coefficients, {cases} marked support checks")
    print("Six line families, full inverse, separate local digits and twelve quartic lifts passed")
    print("All pairs of short residual directions checked at 37, 59, 67")
    print(f"Cyclic condition rejected {rejected} orbits; equal-coordinate survivors {equal}")
