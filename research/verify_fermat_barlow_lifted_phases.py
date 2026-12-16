"""Check the marked Kummer planes, root-level gcds and complementary branches."""

from itertools import combinations
from math import factorial

from flint import fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx
from sympy import isprime, primitive_root

from verify_fermat_eisenstein_phase_directions import root_near, setup, valuation


def unit_log_jet(p, t, degree):
    # Log of (1+delta^2 exp(tX))/(1+delta^2); coefficients in F_p[delta].
    # The positive-degree coefficients of the normalized unit are -delta*t^k/k!.
    data = [(0, -pow(t, k, p)*pow(factorial(k), -1, p) % p) for k in range(degree+1)]
    data[0] = (0, 0)
    powers = [(1, 0)]+[(0, 0)]*degree
    log = [[0, 0] for _ in range(degree+1)]
    for n in range(1, degree+1):
        result = [[0, 0] for _ in range(degree+1)]
        for i, (a, b) in enumerate(powers):
            for j in range(1, degree+1-i):
                c, d = data[j]
                result[i+j][0] += a*c-b*d
                result[i+j][1] += a*d+b*c-b*d
        powers = [(a % p, b % p) for a, b in result]
        scale = (-1)**(n+1)*pow(n, -1, p)
        for k, (a, b) in enumerate(powers):
            log[k][0] += scale*a
            log[k][1] += scale*b
    return [v % p for coeff in log[1:] for v in coeff]+[0]


def check_marked_ranks(p):
    degree = min(4, p-2)
    ctx = fmpz_mod_ctx(p)
    jets = [unit_log_jet(p, t, degree) for t in range(p)]
    xi = [1]+[0]*(2*degree)
    ramified = [0]*(2*degree)+[1]
    midpoints = 0
    for j in range(p):
        for i in range(p):
            if not (i or j):
                continue
            a, b, c = j, -i % p, (i-j) % p
            r = [s-t-i*w for s, t, w in zip(jets[a], jets[b], xi)]
            s = [v-t+(j-i)*w for v, t, w in zip(jets[c], jets[b], xi)]
            sp = [v+w for v, w in zip(s, ramified)]
            for side in (s, sp):
                assert fmpz_mod_mat([r, side], ctx).rank() == 2
            midpoint = len({a, b, c}) == 2
            midpoints += midpoint
            assert fmpz_mod_mat([r, s, xi, ramified], ctx).rank() == 4-midpoint
    assert midpoints == 3*(p-1)
    print("marked phase pairs", p, p*p-1, "midpoints", midpoints)


def check_root_gcd(p, ell):
    digits = 8
    modulus, xi, omega, delta = setup(p, ell, digits)
    chi = pow(delta, pow(p, -1, 3), modulus)
    a0, b0 = delta**2 % modulus, delta
    inv = lambda a: pow(a, -1, modulus)
    r0 = (1+a0)*inv(1+b0) % modulus
    s0 = (a0+b0)*inv(1+b0) % modulus
    assert r0 == chi**(2*p) % modulus and s0 == delta
    a1, b1 = -a0*omega**2*inv(p) % modulus, b0*inv(p) % modulus
    r1 = (a1-r0*b1)*inv(1+b0) % modulus
    s1 = (a1+b1-s0*b1)*inv(1+b0) % modulus
    assert r1 % ell and s1 % ell
    p_root = next(k for k in range(1, ell) if pow(k, p, ell) == p % ell)
    for depth in (1, 2, 3):
        w = ell**depth
        a = a0*root_near(p, 1-omega**2*w, 1, modulus, digits) % modulus
        b = b0*root_near(p, 1+w, 1, modulus, digits) % modulus
        r = (1+a)*inv(1+b) % modulus
        s = (a+b)*inv(1+b) % modulus
        for u, v in ((0, 0), (0, 1), (1, 0), (2, 1)):
            x = root_near(p, r, chi**2*pow(xi, u, modulus), modulus, digits)
            z = root_near(p, p*s, chi*p_root*pow(xi, v, modulus), modulus, digits)
            assert valuation(x*x+x+1, ell, digits) == (depth if u == 0 else 0)
            # An explicit second-order auxiliary on the whole u=0 orbit.
            aux = p*pow(chi**2, p-1, modulus)*s1*(x-chi**2)-r1*(pow(z, p, modulus)*inv(p)-s0)
            if u == 0:
                assert aux % ell**(2*depth) == 0
            else:
                assert aux % ell
    print("second-case lifted gcd and order-two contact", p, ell)


def check_complement(p):
    for ell in range(7, 4000, 6):
        if ell == p or not isprime(ell):
            continue
        digits = 7
        modulus = ell**digits
        delta = pow(pow(int(primitive_root(ell)), (ell-1)//3, ell), ell**(digits-1), modulus)
        chi = pow(delta, pow(p, -1, 3), modulus)
        r = delta**2 % modulus
        for residue in range(ell):
            def f(t, ratio, mod):
                return (pow(ratio-t, p, mod)+pow(1-t, p, mod)+pow(t, p, mod)) % mod

            def derivative(t, ratio, mod):
                return p*(pow(t, p-1, mod)-pow(ratio-t, p-1, mod)-pow(1-t, p-1, mod)) % mod

            if (residue+delta) % ell == 0 or f(residue, r, ell) or not derivative(residue, r, ell):
                continue
            zroot = next((k for k in range(1, ell) if pow(k, p, ell) == p*(1+r-2*residue) % ell), None)
            if zroot is None:
                continue
            x = (chi**2+ell**2) % modulus
            ratio = pow(x, p, modulus)
            t = residue
            for _ in range(digits.bit_length()):
                t = (t-f(t, ratio, modulus)*pow(derivative(t, ratio, modulus), -1, modulus)) % modulus
            z = root_near(p, p*(1+ratio-2*t), zroot, modulus, digits)
            a, b, c = ratio-t, 1-t, t
            assert f(t, ratio, modulus) == 0 and (p*(a+b)-pow(z, p, modulus)) % modulus == 0
            assert valuation(x*x+x+1, ell, digits) == 2 and (t+delta) % ell != 0
            assert f(t, r, ell**2) == 0
            print("complementary simple-root branch", p, ell, residue)
            return
    raise AssertionError("expected a complementary test branch")


def unit_moment_window(p, cap):
    # Compare the Eulerian recurrence with the two components of
    # (qT + T^2)/(1 - T + T^2), with T=exp(z) and q^2+q+1=0.
    ctx = fmpz_mod_poly_ctx(p)
    coefficients = [1]
    for n in range(1, cap):
        coefficients.append(coefficients[-1]*pow(n, -1, p) % p)
    exponential = ctx(coefficients)
    square = exponential**2
    inverse = (1-exponential+square).inverse_series_trunc(cap)
    rational, cubic = square*inverse, exponential*inverse
    poly = [1]
    start, best = 2, (2, 1)
    phases = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]  # powers of -delta^2
    for k in range(2, cap+1):
        val = tuple(sum(v*phases[j % 6][n] for j, v in enumerate(poly)) % p for n in (0, 1))
        assert (val == (0, 0)) == (rational[k-1] == cubic[k-1] == 0)
        if val == (0, 0):
            start = k+1
        elif k-start > best[1]-best[0]:
            best = start, k
        r = k-1
        old = poly
        poly = [((j+1)*(old[j] if j < len(old) else 0)+(r+1-j)*(old[j-1] if j else 0)) % p
                for j in range(r+1)]
    print("consecutive nonzero moments", p, "through", cap, "interval", best)
    return best


def check_first_irregular_prime():
    p = 37
    # The finite expansion of q/(1+q) gives the logarithmic derivatives
    # after applying (q d/dq)^(k-1). The denominator is nonzero.
    for q in (10, 26):
        zeros = [k for k in range(2, 36) if sum(
            (-1)**(a-1)*pow(q, a, p)*pow(a, k-1, p) for a in range(1, p)) % p == 0]
        assert zeros == [18, 32]
    assert pow(3, 18, p) == 1

    def residue(ell, xi, delta):
        assert isprime(ell) and xi != 1 and pow(xi, p, ell) == 1
        assert delta != 1 and pow(delta, 3, ell) == 1
        unit = 1
        for t in range(1, p):
            h = (1+delta**2*pow(xi, t, ell))*pow(1+delta**2, -1, ell) % ell
            unit = unit*pow(h, pow(t, 4, p), ell) % ell
        return unit

    assert residue(223, 60, 183) == 15 and pow(15, 6, 223) == 8
    cosets = {frozenset((t, 10*t % p, 26*t % p)) for t in range(1, p)}
    assert len(cosets) == 12 and set.union(set(), *cosets) == set(range(1, p))
    assert all(sum(v**4 for v in triple) % p == 0 for triple in cosets)

    triples = [triple for triple in combinations(range(p), 3) if sum(triple) % p == 0]
    cases = 0
    for d in range(1, p):
        for e in range(p):
            w = [d]+[(d+e*pow(t, 18, p)+pow(t, 4, p)) % p for t in range(1, p)]
            support = {t for t, value in enumerate(w) if value}
            if len(support) != 33:
                continue
            cases += 1
            possible = [set(triple) for triple in triples if set(triple) <= support
                        and sum(w[t] for t in triple) % p == 0]
            assert set().union(*possible) < support
    assert cases == 81
    ell, xi, delta = 332198803, 97349178, 134242172
    exponent = (ell-1)//p
    a, b = delta**2*pow(xi, 18, ell) % ell, delta*pow(xi, 5, ell) % ell
    r, s = (1+a)*pow(1+b, -1, ell) % ell, (a+b)*pow(1+b, -1, ell) % ell
    assert (r, s) == (296812553, 273102888)
    assert all(pow(v, exponent, ell) == 1 for v in (xi, p, r, s))
    assert residue(ell, xi, delta) == 69673696 and pow(69673696, exponent, ell) == 58276371
    print("p=37: exact minimum 12 markings; 81 extremal supports eliminated; both residue witnesses verified")

    directions = [(j, 1) for j in range(p)]+[(1, 0)]
    cols = [[pow(t, 31, p) for t in (j, i, j-i)] for j, i in directions]
    assert fmpz_mod_mat(cols, fmpz_mod_ctx(p)).rank() == 3
    assert all((a[0]*b[1]-a[1]*b[0]) % p for a, b in combinations(cols, 2))
    weights = {1: 27, 2: 31, 19: 16}
    grid = {(0, 0): 0}
    for index, (j, i) in enumerate(directions):
        for t in range(1, p):
            grid[t*j % p, t*i % p] = weights.get(index, 0)*pow(t, 5, p) % p
    assert len(grid) == p*p
    for v in range(p):
        for coord in (lambda j, i: j, lambda j, i: i, lambda j, i: (j-i) % p):
            assert sum(w for (j, i), w in grid.items() if coord(j, i) == v) % p == 0
    print("p=37: Artin line sums have rank 3; all 111 sums checked on the minimum-support solution")


if __name__ == "__main__":
    check_first_irregular_prime()
    for prime in (5, 7, 11, 13, 17, 31, 37, 67):
        check_marked_ranks(prime)
    for prime, ell in ((5, 31), (7, 43), (11, 1453), (37, 32191)):
        check_root_gcd(prime, ell)
    for prime in (5, 7, 11, 37):
        check_complement(prime)
    for prime in (37, 59, 67, 691, 16843, 2124679):
        unit_moment_window(prime, min(prime-2, 1024))
