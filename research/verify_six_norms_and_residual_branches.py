"""Check the paired norm character, residual Newton polygon and marked local models."""

from itertools import permutations
from math import comb, prod

from flint import fmpz_mod_poly_ctx
from sympy import isprime, nthroot_mod

from verify_external_ideal_norm_and_fibres import coefficients, find_branch
from verify_fermat_endpoint_and_four_ideals import endpoint, local_log
from verify_fermat_linear_root_sum import power_root
from verify_fermat_ordinary_coordinate_characters import CyclotomicRing
from verify_marked_norm_fibers import circular_units, lift_simple_root, root_mod_prime


def paired_character(p, h, scale):
    e, H = p-1, p*h-1
    digits = H+h+10
    ring = CyclotomicRing(p, p**(digits+4))
    zero = (0,)*p
    xi = ring.monomial(1)
    pi = ring.add(ring.one, xi, -1)
    c = scale*p**h
    b = -power_root(1+c**p, p, digits+4)
    X, Y, Z = 1+b, b+c, 1+c
    # pi^e/p is a unit with residue -1; invert it by Newton iteration.
    unit = tuple(v//p for v in ring.power(pi, e))
    inv = ring.add(zero, ring.one, -1)
    error = ring.add(ring.one, ring.mul(inv, unit), -1)
    while any(error):
        inv = ring.mul(inv, ring.add(ring.one, error))
        error = ring.add(ring.one, ring.mul(inv, unit), -1)

    def norm_log(denominator):
        t = X*pow(denominator, -1, ring.modulus)
        z = ring.add(zero, ring.add(pi, ring.one, -t), pow(2, -1, ring.modulus))
        value = zero
        for i in range(p, 0, -1):
            term = ring.add(ring.one, ring.monomial(p-i), (-1)**(p-i))
            value = ring.add(ring.mul(value, z), term, -(-1)**i*comb(p, i))
            if i == p:
                value = ring.add(value, ring.one, -1)
        numerator = ring.add(zero, value, -2**e)
        assert all(v % p == 0 for v in numerator)
        normalized = ring.mul(tuple(v//p for v in numerator), inv)
        return local_log(ring, normalized, digits)

    def odd(vector):
        diff = ring.add(vector, ring.sigma(vector, p-1), -1)
        return ring.add(zero, diff, pow(2, -1, ring.modulus))

    combined = odd(ring.add(norm_log(Y), norm_log(Z)))
    assert ring.pi_valuation(combined) == e*(H+h)-1
    beta = ring.one
    for j in range(1, p):
        beta = ring.add(beta, ring.monomial(j+1), -j*(X//p))
    corrected = ring.add(ring.add(zero, combined, Y*Z), odd(local_log(ring, beta, digits)),
                         (p+1)*(Y+Z))
    expected = ring.add(zero, pi, X*(Y+Z)*pow(6, -1, ring.modulus))
    assert ring.pi_valuation(corrected) == e*(H+h)+1
    assert ring.pi_valuation(ring.add(corrected, expected, -1)) > e*(H+h)+1
    for exponent in (1, 2, p, 2*p, p*p):
        full_log = ring.add(zero, corrected, 2*exponent)
        depth = sum(exponent % p**k == 0 for k in (1, 2))
        assert ring.pi_valuation(full_log) == e*(H+h+depth)+1


def residual_digits(p):
    ctx = fmpz_mod_poly_ctx(p)
    alpha = ctx([0, 1])
    mod = alpha**(p-1)-2
    u = 1-2*alpha
    # Coefficients of S_k through degree 2 in lambda. The lambda^2
    # correction to u only enters x=lambda*u at degree 3.
    slope = [u+1, u-1, 1-u]
    for i in range(1, p):
        n = p-i
        constants = [-2, 2, 0]
        signs = [1, (-1)**i, 1]
        coeffs = [sum((sg*comb(n, j)*a**(n-j)*b**j
                       for sg, a, b in zip(signs, constants, slope)), ctx(0)) % mod
                  if j <= n else ctx(0) for j in range(3)]
        assert coeffs[0] == 0
        if i == 1:
            linear, quadratic = coeffs[1:]
    l = linear.inverse_mod(mod)
    D1 = -(p-1)*pow(2, -1, p)
    m = ((D1*l-quadratic*l*l)*l) % mod
    # lambda=l*k^e+m*k^(2e); the coefficient after removing a pth
    # power from z/s is -(m+l^2) at degree 2p-1.
    assert (2*m+l*l) % mod == 0
    assert ((m+l*l) % mod).gcd(mod) == ctx(1)
    # The lambda^2 correction to the norm of x/lambda vanishes on each
    # Frobenius orbit, also when the non-cusp polynomial is locally reducible.
    y, trace = alpha, ctx(0)
    while True:
        trace = (trace+y*y-y) % mod
        y = y.pow_mod(p, mod)
        if y == alpha:
            break
    assert trace == 0
    return p-1


def powers_mod_q(p, q):
    ctx = fmpz_mod_poly_ctx(q)
    root = root_mod_prime(p, q)
    labels = {}
    for j in range(1, p):
        xi = pow(root, j, q)
        for g, mult in ctx(coefficients(-xi, p, q)).roots():
            x = (1-xi-2*int(g)) % q
            labels.setdefault(x, []).append((xi, int(mult)))
    return labels


def F(x, z, p, modulus):
    return (pow(x+z-1, p, modulus)+pow(x+1-z, p, modulus)+pow(1+z-x, p, modulus)) % modulus


def Fz(x, z, p, modulus):
    return p*(pow(x+z-1, p-1, modulus)-pow(x+1-z, p-1, modulus)
              + pow(1+z-x, p-1, modulus)) % modulus


def norm_form(x, y, xi, p, modulus):
    argument = (1-xi-x*pow(y, -1, modulus))*pow(2, -1, modulus) % modulus
    value = 0
    for coefficient in reversed(coefficients(-xi, p, modulus)):
        value = (value*argument+coefficient) % modulus
    return value*pow(2*y, p-1, modulus) % modulus


def find_residual_example(p, gamma, search_limit):
    for q in range(1+2*p, search_limit+1, 2*p):
        if (q-1) % (p*p) == 0 or not isprime(q):
            continue
        labels = powers_mod_q(p, q)
        ctx = fmpz_mod_poly_ctx(q)
        V = ctx([0, 1])
        for x, choice in labels.items():
            if not x or len(choice) != 1 or choice[0][1] != 1:
                continue
            xi = choice[0][0]
            if pow(gamma*x, (q-1)//p, q) != 1:
                continue
            W = endpoint(xi, p, p, p, q)
            symbol = pow(W, (q-1)//p, q)
            if symbol == 1:
                continue
            poly = (x+V-1)**p+(x+1-V)**p+(1+V-x)**p
            for residue, mult in poly.roots():
                z = int(residue)
                if mult != 1 or not z or pow(z, (q-1)//p, q) != 1 or (z+xi) % q == 0:
                    continue
                coords = (x, 1, z)
                vanishing = [(i, j) for i, j in permutations(range(3), 2)
                             if coords[i]*pow(coords[j], -1, q) % q in labels]
                if vanishing == [(0, 1)]:
                    return q, xi, x, z, symbol
    raise AssertionError(f"No residual sample found for {p=} and {gamma=}")


def lift_example(p, gamma, sample):
    q, xi, x, z, _ = sample
    all_orders = []
    for w in (1, 2, 3):
        modulus = q**(w+2)
        root = lift_simple_root(xi, p, 1, q, w+2)
        n0 = int(nthroot_mod(gamma*x, p, q))
        n = n0
        # Lift the selected norm root as a polynomial in the integer root n.
        for j in range(1, w+2):
            place = q**j
            mod = place*q
            def poly(n_value):
                return norm_form(pow(n_value, p, mod)*pow(gamma, -1, mod), 1, root, p, mod)
            error = poly(n)
            derivative = (poly(n+place)-error)//place
            n = (n-place*(error//place)*pow(derivative, -1, q)) % mod
        n = (n+q**w) % modulus
        x_new = pow(n, p, modulus)*pow(gamma, -1, modulus) % modulus
        z_new = z
        for j in range(1, w+2):
            mod = q**(j+1)
            z_new = (z_new-F(x_new, z_new, p, mod)*pow(Fz(x_new, z_new, p, mod), -1, mod)) % mod
        m = lift_simple_root(int(nthroot_mod(z, p, q)), p, z_new, q, w+2)
        a, b, c = [num*pow(2, -1, modulus) % modulus for num in
                   (x_new+z_new-1, x_new+1-z_new, 1+z_new-x_new)]
        assert (pow(a, p, modulus)+pow(b, p, modulus)+pow(c, p, modulus)) % modulus == 0
        assert (gamma*(a+b)-pow(n, p, modulus)) % modulus == 0
        assert (a+c-pow(m, p, modulus)) % modulus == 0 and (b+c) % modulus == 1
        value = norm_form(x_new, 1, root, p, modulus)
        assert value % q**w == 0 and value % q**(w+1)
        coords = (x_new, 1, z_new)
        orders = []
        for i, j in permutations(range(3), 2):
            value = 1
            for label in range(1, p):
                value = value*norm_form(coords[i], coords[j], pow(root, label, modulus), p, modulus) % modulus
            orders.append(next((n for n in range(w+2) if value % q**(n+1)), w+2))
        all_orders.append(orders)
    return all_orders


def matched_orders(p, gamma):
    q, xi2, g, _ = find_branch(p, gamma, central=False)
    for w in (1, 2, 3):
        modulus = q**(w+2)
        lifted = lift_simple_root(xi2, p*p, 1, q, w+2)
        xi = pow(lifted, p, modulus)
        z = pow(-lifted+q**w, p, modulus)
        x = 1-xi-2*g
        for j in range(1, w+2):
            mod = q**(j+1)
            derivative = p*(pow(x+z-1, p-1, mod)+pow(x+1-z, p-1, mod)
                            -pow(1+z-x, p-1, mod))
            x = (x-F(x, z, p, mod)*pow(derivative, -1, mod)) % mod
        assert pow(gamma*x, (q-1)//p, q) == 1
        first = norm_form(x, 1, xi, p, modulus)
        second = norm_form(x, z, pow(xi, -1, modulus), p, modulus)
        assert first % q**w == second % q**w == 0
        assert first % q**(w+1) or second % q**(w+1)


def rank_37():
    p, q, xi = 37, 5477, 4191
    assert next(i for i in range(1, p) if pow(2, i, p) == 1) == p-1
    units = circular_units(p, xi, q)
    values = []
    for l in range(2, p-2, 2):
        value = prod(pow(u, pow(j, l, p), q) for j, u in units.items()) % q
        symbol = pow(value, (q-1)//p, q)
        values.append(next(i for i in range(p) if pow(xi, i, q) == symbol))
    assert len(values) == 17 and all(values)
    return values


if __name__ == "__main__":
    print("Wild geometric branch digits:", sum(residual_digits(p) for p in (5, 7, 11, 13, 17, 19, 23, 37)))
    for p in (11, 13, 17):
        for h in (2, 3, 4):
            for scale in (1, -2):
                paired_character(p, h, scale)
    print("Paired norms with weight-one leading coefficient: 18 local models")
    print("17 circular-unit coordinates for p=37:", rank_37())
    for p in (5, 7, 11, 13):
        for gamma in (1, p):
            matched_orders(p, gamma)
    print("Matched opposite-denominator valuations: 24 checks")
    for p in (5, 7, 11, 37):
        for gamma in (1, p):
            sample = find_residual_example(p, gamma, 400000)
            assert lift_example(p, gamma, sample) == [[w, 0, 0, 0, 0, 0] for w in (1, 2, 3)]
            print("p, multiplier, (q, xi, x, z, W symbol):", p, gamma, sample)
    for p, sample in ((5, (271, 10, 145, 188, None)), (7, (43, 11, 6, 36, None))):
        print("Exceptional common prime, six valuations:", p, sample[0], lift_example(p, 1, sample))
