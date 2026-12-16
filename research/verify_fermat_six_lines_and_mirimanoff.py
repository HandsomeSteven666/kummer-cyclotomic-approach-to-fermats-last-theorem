"""Verify six-line identities as polynomials and check the marked-prime examples."""

from functools import lru_cache
from itertools import combinations
from math import comb, gcd

from sympy import Poly, QQ, bernoulli, cancel, factorint, isprime, primerange, symbols


t = symbols("t")
directions = [(1, 0), (0, 1), (1, -1), (1, 1), (1, -2), (-2, 1)]


def polynomial_test(p):
    def poly(value):
        return Poly(value, t, modulus=p)

    x, y, z = poly(t), poly(1-t), poly(-1)
    q = x*x+x*y+y*y
    powers = [q**k for k in range(p+1)]
    L, D = [poly(sum(pow(k, -n, p)*t**k for k in range(1, p))) for n in [1, 2]]
    row_values = {d: [] for d in (2, 3, 4)}
    # Use the cumulants of the six actual principal generators, not their
    # finite-polylog expressions. The nth numerator has denominator Q^n.
    for row, (a, b, c) in enumerate([(x, z, y), (y, z, x), (x, y, z),
                                     (x, y, z), (x, z, y), (y, z, x)]):
        is_quad = row < 3
        phase = 1 if is_quad else -1
        derivatives = [None]+[a*b+pow(2, j, p)*b*b if is_quad else -c*c
                              for j in range(1, p-1)]
        cumulants = [poly(0)]
        for n in range(1, p-1):
            value = phase*powers[n-1]*derivatives[n]
            for j in range(1, n):
                value -= (phase*comb(n-1, j) % p)*powers[j-1]*derivatives[j]*cumulants[n-j]
            cumulants.append(value)
        for d in row_values:
            row_values[d].append(cumulants[p-d])

    basis = [(-1, -1, 0, 1, 0, 0), (0, 1, -1, 0, 1, 0),
             (1, 0, 1, 0, 0, 1), (-1, 1, 1, 0, 0, 0)]
    def value(rows, b):
        return sum((k*s for k, s in zip(b, rows)), poly(0))

    for b in basis[:3]:
        assert 2*q*q*value(row_values[2], b) == -L*L
    T = x**p
    cyc = value(row_values[2], basis[3])
    assert 2*(1-T)*q*q*cyc == -4*D*powers[p]-(1+T)*L*L
    B = bernoulli(p-3)
    bmod = int(B.p)*pow(int(B.q), -1, p) % p

    @lru_cache(None)
    def reconstruct(d, b):
        if d == 2:
            # The first three basis elements are isolated by their last
            # three entries; solve the third coordinate for the fourth one.
            weights = [b[3], b[4], b[5], (b[2]+b[4]-b[5]) % p]
            assert all(sum(v[i]*k for v, k in zip(basis, weights)) % p == b[i] % p
                       for i in range(6))
            return value([value(row_values[2], v) for v in basis], weights)
        bm = tuple(a*m % p for a, (m, n) in zip(b, directions))
        bn = tuple(a*n % p for a, (m, n) in zip(b, directions))
        rhs = (-y*reconstruct(d-1, bm)+x*reconstruct(d-1, bn)).exquo(x*y)
        derivative = powers[d-1]*rhs
        initial = -2*b[1]*bmod*pow(9, -1, p) if d == 3 else 0
        n0 = poly(initial)
        for (j,), coef in derivative.terms():
            if coef:
                assert (j+1) % p != 0
                n0 += poly(int(coef)*pow(j+1, -1, p)*t**(j+1))
        rem0, rem1, rem2 = [f.rem(q) for f in (n0, T, T*T)]
        a, c = int(rem1.nth(0)), int(rem1.nth(1))
        b0, d0 = int(rem2.nth(0)), int(rem2.nth(1))
        e, f = -int(rem0.nth(0)), -int(rem0.nth(1))
        inv = pow(a*d0-b0*c, -1, p)
        result = (n0+(inv*(e*d0-b0*f) % p)*T+(inv*(a*f-e*c) % p)*T*T).exquo(powers[d])
        assert result == value(row_values[d], b)
        return result

    # Independent closed forms. The six rows above came from the actual
    # generators. Here the three fourth polylogarithms use only Mobius arguments.
    coeffs = [pow(k, -4, p) for k in range(1, p)]
    u4 = sum((c*x**k for k, c in enumerate(coeffs, 1)), poly(0))
    v4 = sum((c*y**k for k, c in enumerate(coeffs, 1)), poly(0))
    w4 = sum((c*x**k*(-y)**(p-k) for k, c in enumerate(coeffs, 1)), poly(0))
    scale = T*(T-1)
    for b, linear, u, v, w in [
            ((3, 6, -3, -1, 1, 0), T-2, -2, 4, 2),
            ((6, 3, 3, -1, 0, 1), -T-1, -4, 2, -2)]:
        numerator = reconstruct(4, b)
        assert numerator.degree() <= 2*p-8
        lhs = 12*scale*powers[4]*numerator
        rhs = linear*L**4 + 12*powers[p]*(u*T*u4 + v*(T-1)*v4 + w*scale*w4)
        assert lhs == rhs


def radical_ranks(p):
    # Once A_a+A_b+A_c=0, the tau-odd conditions become two-column rows.
    cc = {1: 1, 5: -11, 7: 301}
    counts = [0, 0, 0]  # generic, midpoint, axis
    for i, j in [(1, k) for k in range(p)]+[(0, 1)]:
        a, b, c = (-j) % p, i, (j-i) % p
        rows = [(coeff*(a**k-c**k) % p, coeff*(b**k-c**k) % p)
                for k, coeff in cc.items()]
        rank_two = any((x*v-y*u) % p for x, y in rows for u, v in rows)
        assert any(x or y for x, y in rows)
        generic = len({a, b, c}) == 3 and a*b*c != 0
        assert rank_two == generic
        counts[0 if generic else 1 if a*b*c else 2] += 1
    assert counts == [p-5, 3, 3]
    assert (91 if p != 13 else -3485) % p


def marked_primes():
    p = 37
    # Each row specifies ell, delta and xi. Frobenius digits are recomputed.
    examples = [
        (-1, 0, (1, 1, 1), 1, [(98347, 30699, 13436), (104119, 20542, 30074),
                                 (323233, 92859, 179271)]),
        (1, 3, (1, 1, 1), 1, [(6883, 6663, 6759), (41959, 40412, 7989),
                                (163171, 89856, 39288)]),
        (1, -1, (1, 1, 1), 2, [(65713, 33078, 64485), (147853, 73593, 20409),
                                  (197137, 64300, 114520)]),
        (1, -1, (p, 1, 1), 1, [(4219, 112, 393), (23977, 9276, 21949),
                                  (62827, 7473, 30473)]),
    ]
    dets = []
    for i, j, gamma, cyclo_depth, places in examples:
        digits = []
        for ell, delta, r in places:
            assert isprime(ell) and pow(r, p, ell) == 1 and r != 1
            assert (delta**2+delta+1) % ell == 0
            n = (ell-1)//p
            roots = [pow(r, k, ell) for k in range(p)]
            conjugate_branch = {delta*delta*s % ell for s in roots}
            assert sum((-1-delta*s) % ell in conjugate_branch for s in roots) == 1
            a, b = delta*pow(r, i, ell) % ell, delta*delta*pow(r, j, ell) % ell
            sums = [g*s % ell for g, s in zip(gamma, [b+1, a+1, a+b])]
            assert all(sums) and len({pow(s, n, ell) for s in sums}) == 1
            assert (pow(a, p, ell)+pow(b, p, ell)+1) % ell == 0
            assert (ell-1) % p**cyclo_depth == 0
            vals = [(ell-1)//p**cyclo_depth % p]
            for weight in [2, 4]:
                eta = 1
                for k in range(1, p):
                    eta = eta*pow(1-roots[k], pow(k, -weight, p), ell) % ell
                vals.append(roots.index(pow(eta, n, ell)))
            digits.append(vals)
        (a,b,c),(d,e,f),(g,h,k) = digits
        determinant = (a*(e*k-f*h)-b*(d*k-f*g)+c*(d*h-e*g)) % p
        assert determinant != 0
        dets.append(determinant)
    return dets


def fourth_digits(p):
    def dn(r):
        return sum(pow(r, j, p)*pow(j, -4, p) for j in range(1, p)) % p
    def kn(r):
        return -dn(r)*pow(1-r, -1, p) % p
    a = (pow(27, -1, p)*kn(-8)-kn(-2)) % p
    defect = (kn(-pow(2, -1, p))+9*a-kn(4)) % p
    return defect, dn(pow(2, -1, p))


def residual_certificates():
    y = -1-t
    tests = [
        (1, 2, 4, 9*13, 1, {13: 2}),
        (1, 3, 6, 27*433, 1, {433: 4}),
        (1, 4, 3, 23, 3, {23: 1}),
        (2, 3, 8, 81*79*331, 1, {79: 6, 331: 6}),
        (1, 5, 10, 243*2427001, 1, {2427001: 8}),
    ]
    def minors(a, b, n):
        return [int(a.nth(i))*int(b.nth(j))-int(a.nth(j))*int(b.nth(i))
                for i, j in combinations(range(n), 2)]
    for m, n, degree, disc, content, bad in tests:
        d, g = m+n, t**m*y**n
        factor = g-1 if (m-n) % 3 == 0 else g*g+g+1
        R = Poly(cancel(factor/(t*t+t+1)), t, domain=QQ).monic()
        assert R.set_modulus(2).is_irreducible and R.degree() == degree
        U, V = -n*t/y+d*t, -m*y/t+d*y
        u1, v1 = n*n*t/y**2-d*d*t*y, -m*m*y/t**2+d*d*t*y
        P = Poly(cancel(t*t*y*y*(V*u1-U*v1)), t).set_domain(QQ).rem(R)
        L = Poly(cancel(t*t*y*y*(n*u1-m*v1)), t).set_domain(QQ).rem(R)
        assert abs(R.discriminant()) == disc
        assert gcd(*minors(P, L, degree)) == content
        assert set(bad) == {p for p in factorint(disc*content) if p >= 11}
        for p, good_degree in bad.items():
            h = R.set_modulus(p)
            sf = h.exquo(h.gcd(h.diff()))
            simple = sf.exquo(sf.gcd(h.exquo(sf)))
            assert simple.degree() == good_degree
            a, b = P.set_modulus(p).rem(simple), L.set_modulus(p).rem(simple)
            if good_degree > 1:
                assert any(k % p for k in minors(a, b, good_degree))
            else:
                assert (p, m, n) == (23, 1, 4)


def exceptional_cubic():
    p = 23
    rows = [
        [(2347,2100,1925,2329),(21529,16197,20944,11688),(37537,16369,828,13916)],
        [(21529,16197,20944,11688),(37537,33534,8149,11756),(68311,51987,58798,12384)],
        [(21529,16197,20944,11688),(68311,21070,47443,14096),(77419,70078,75421,19454)],
        [(21529,16197,20944,11688),(86389,62025,33675,36636),(107641,7866,39855,8593)],
    ]
    expected = [[(10,19,9),(16,15,6),(22,1,15)],
                [(16,15,6),(22,20,9),(3,20,7)],
                [(16,15,6),(3,18,6),(8,16,3)],
                [(16,15,6),(7,13,14),(11,1,4)]]
    for row, places in enumerate(rows):
        gamma = [1, 1, 1]
        if row:
            gamma[row-1] = p
        digits = []
        for ell, r, a, b in places:
            assert isprime(ell) and (ell-1) % (3*p) == 0
            roots = [pow(r, i, ell) for i in range(p)]
            assert len(set(roots)) == p and pow(r, p, ell) == 1
            assert a*pow(b, 4, ell) % ell == r
            th = pow(a, p, ell)
            assert (th**3+3*th**2+2*th-1) % ell == 0
            assert (3*th**2+6*th+2) % ell != 0
            assert (th+pow(b, p, ell)+1) % ell == 0
            vals = [g*s % ell for g, s in zip(gamma, (1+b, 1+a, a+b))]
            assert all(vals) and len({pow(s, (ell-1)//p, ell) for s in vals}) == 1
            dig = [(ell-1)//p % p]
            for weight in [2, 4]:
                eta = 1
                for j in range(1, p):
                    eta = eta*pow(1-roots[j], pow(j, -weight, p), ell) % ell
                dig.append(roots.index(pow(eta, (ell-1)//p, ell)))
            digits.append(tuple(dig))
        assert digits == expected[row]
        (a,b,c),(d,e,f),(g,h,k) = digits
        assert (a*(e*k-f*h)-b*(d*k-f*g)+c*(d*h-e*g)) % p


if __name__ == "__main__":
    for p in [11, 13, 17, 19, 23, 31, 37]:
        polynomial_test(p)
    primes = list(primerange(11, 1100))
    for p in primes:
        radical_ranks(p)
    assert fourth_digits(1093) == (846, 617)
    assert fourth_digits(3511) == (271, 3241)
    residual_certificates()
    exceptional_cubic()
    print("Seven primes passed the polynomial reconstructions and both fourth-order closed forms")
    print("Directions checked:", sum(p+1 for p in primes), "at", len(primes), "primes")
    print("Four Frobenius determinants mod 37:", marked_primes())
    print("Five residual polynomials and four exceptional p=23 Frobenius matrices verified")
