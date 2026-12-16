"""Check explicit prime ideals, conductor depths, and joint formal branches."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt

from flint import nmod_mat, nmod_poly
from sympy import isprime


def marked_prime(p, a):
    q = sum(a**i for i in range(p))
    assert isprime(q) and pow(a, p, q) == 1 and a % q != 1
    # The principal prime (a-xi) has norm q. Choose a compatible p-power root.
    m = q-1
    modulus = 1
    while m % p == 0:
        m //= p
        modulus *= p
    for candidate in range(2, q):
        top = pow(candidate, m, q)
        base = pow(top, modulus//p, q)
        if base != 1:
            step = next(i for i in range(1, p) if pow(base, i, q) == a % q)
            eta = pow(top, step, q)
            break
    assert pow(eta, modulus//p, q) == a % q
    frobenius_logs = {pow(eta, i, q): i for i in range(modulus)}
    return q, modulus, m, eta, frobenius_logs


def ray_value(p, a, b, k):
    q, modulus, m, eta, logs = marked_prime(p, a)
    e = p-1
    # Teichmuller lifts modulo p^D. t=1-k, so the projector uses i^(k-1).
    coefficients = [(pow(i, modulus//p*(k-1), modulus)*pow(e, -1, modulus))
                    % modulus for i in range(1, p)]
    value = 0
    gamma = 1
    for i, coefficient in enumerate(coefficients, 1):
        residue = (b-pow(a, i, q)) % q
        local_log = logs[pow(residue, m, q)]*pow(m, -1, modulus) % modulus
        value += coefficient*local_log
        gamma = gamma*pow(residue, coefficient, q) % q
    value %= modulus
    assert pow(gamma, m, q) == pow(eta, m*value, q)
    assert logs[pow(a, m, q)]*pow(m, -1, modulus) % modulus == modulus//p
    # The projected principal ideal (b-xi)^e_t has the predicted local log.
    assert sum(coefficients) % modulus == 0
    return value, modulus


def joint_contact():
    p, ell, limit = 7, 1009, 7
    m = (p-1)//2
    xi = next(z for z in range(2, ell) if pow(z, p, ell) == 1)
    monomials = [(a, b, c, d, j) for a, b, c, d in product(range(p), repeat=4)
                 for j in range(limit-m*(a+b+c)-d+1)]
    r = len(monomials)-1
    assert r+2 < ell
    one, T = nmod_poly([1], ell), nmod_poly([0, 1], ell)
    modulus = T**(r+2)
    exponent = pow(p, -1, ell)
    Z = (one+T**p).pow_mod(exponent, modulus)*pow(xi, -1, ell)

    def radical(k, reverse=False):
        D = one
        for i in range(1, p):
            factor = Z-pow(xi, i, ell)*T if reverse else one+pow(xi, i, ell)*T
            D = D*factor.pow_mod(pow(i, k-1, p), modulus) % modulus
        # Unit constant term after extracting Z^m on the reverse branch.
        scale = pow(xi, -m, ell) if reverse else 1
        root = (D*pow(scale, -p, ell)).pow_mod(exponent, modulus)*scale
        assert root.pow_mod(p, modulus) == D
        return root

    Y2, Y4, V4 = radical(2), radical(4), radical(4, True)
    base = []
    for a, b, c, d, j in monomials:
        column = T**j
        for x, power in zip((Y2, Y4, V4, Z), (a, b, c, d)):
            column = column*x.pow_mod(power, modulus) % modulus
        base.append(column)
    for labels in [(0, 0, 0), (1, 4, 3), (2, 0, 1)]:
        scale = [pow(xi, sum(i*j for i, j in zip(mon, labels)) % p, ell)
                 for mon in monomials]
        columns = [c*s for c, s in zip(base, scale)]
        matrix = nmod_mat([[int(c[h]) for c in columns] for h in range(r)], ell)
        kernel, dimension = matrix.nullspace()
        assert dimension > 0
        coefficients = [int(kernel[i, 0]) for i in range(r+1)]
        assert any(coefficients)
        assert sum((v*c for v, c in zip(coefficients, columns)),
                   nmod_poly([], ell)) % T**r == 0
    return r, matrix.rank()


def check_cusp_ranks(p):
    # Three blocks are the three cusp families; include all six Rohrlich rows.
    e = p-1
    def row(degree, blocks):
        return [b*pow(i, degree, p) % p for b in blocks for i in range(p)]
    relations = [row(0, blocks) for blocks in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
    relations.extend([row(1, (1, -1, 0)), row(1, (1, 0, -1)), row(2, (1, 1, 1))])
    base_rank = nmod_mat(relations, p).rank()
    assert base_rank == 6
    selected = [row(1, (0, 1, 0))]
    for k in range(4, p-2, 2):
        selected += [row(k-1, (0, 1, 0)), row(k-1, (0, 0, 1))]
    assert nmod_mat(relations+selected, p).rank() == base_rank+len(selected)
    assert nmod_mat(relations+selected+[row(1, (0, 0, 1))], p).rank() == base_rank+len(selected)
    assert len(selected) == e-3


def rational_reconstruction(residue, modulus):
    """Find the unique reduced n/d bounded by floor(sqrt((modulus-1)/2))."""
    bound = isqrt((modulus-1)//2)
    previous, current = modulus, residue % modulus
    previous_den, den = 0, 1
    while current > bound:
        quotient, remainder = divmod(previous, current)
        previous, current = current, remainder
        previous_den, den = den, previous_den-quotient*den
    if den < 0:
        current, den = -current, -den
    if not (0 < den <= bound and gcd(current, den) == gcd(den, modulus) == 1):
        return None
    assert (current-residue*den) % modulus == 0
    return current, den


def lift_root(p, q, exponent, residue, target):
    """Hensel lift residue^p=target to q^exponent, with q distinct from p."""
    assert q != p and exponent > 0 and residue % q
    assert (pow(residue, p, q)-target) % q == 0
    precision, root = 1, residue % q
    while precision < exponent:
        precision = min(2*precision, exponent)
        modulus = q**precision
        derivative = p*pow(root, p-1, modulus)
        root = (root-(pow(root, p, modulus)-target)*pow(derivative, -1, modulus)) % modulus
    return root


def reconstruct_block(p, marks, lambda_exponent=0):
    """Input (q, v_q(a), xi mod q, theta mod q) records and delta_c-delta_b."""
    residues, moduli = [0, 0], [1, 1]
    for q, multiplicity, xi, theta in marks:
        assert isprime(q) and pow(xi, p, q) == 1 and xi % q != 1
        base_modulus = q**multiplicity
        omega = lift_root(p, q, p*multiplicity, xi, 1)
        lifted_theta = lift_root(p, q, multiplicity, theta,
                                 omega*pow(p, lambda_exponent, base_modulus))
        for i, (value, modulus) in enumerate([(omega, base_modulus**p),
                                               (lifted_theta, base_modulus)]):
            step = (value-residues[i])*pow(moduli[i], -1, modulus) % modulus
            residues[i] += moduli[i]*step
            moduli[i] *= modulus
    return tuple(rational_reconstruction(t, n) for t, n in zip(residues, moduli))


def check_reconstruction():
    for modulus in (17, 25, 37, 69, 101, 121, 181):
        bound = isqrt((modulus-1)//2)
        expected = {}
        for d in range(1, bound+1):
            if gcd(d, modulus) == 1:
                for n in range(-bound, bound+1):
                    if gcd(n, d) == 1:
                        expected[n*pow(d, -1, modulus) % modulus] = (n, d)
        assert all(rational_reconstruction(x, modulus) == expected.get(x)
                   for x in range(modulus))
    p = 5
    marks = []
    for q, exponent in [(101, 2), (251, 1), (401, 3)]:
        theta = next(t for t in range(2, q)
                     if pow(t, p*p, q) == 1 and pow(t, p, q) != 1)
        xi = pow(theta, p, q)
        marks.append((q, exponent, xi, theta))
    assert reconstruct_block(p, marks) == (None, None)
    q, v, xi, theta = marks[-1]
    marks[-1] = q, v, pow(xi, 14, q), pow(theta, 14, q)
    result = reconstruct_block(p, marks)
    assert all(x is not None for x in result)
    for fraction, power in zip(result, (p, 1)):
        if fraction is not None:
            n, d = fraction
            for q, v, xi, theta in marks:
                modulus = q**(v*power)
                residue = n*pow(d, -1, modulus) % modulus
                assert residue % q == (xi if power == p else theta)
                assert pow(residue, p if power == p else p*p, modulus) == 1
    return result


def check_depth_and_density():
    p = 5
    for q in (101, 251, 401):
        theta0 = next(t for t in range(2, q) if pow(t, 25, q) == 1 and pow(t, 5, q) != 1)
        for h in (1, 2, 3):
            precision = p*h+2
            modulus = q**precision
            theta = lift_root(p*p, q, precision, theta0, 1)
            xi = pow(theta, p, modulus)
            a, b = q**h, 1
            c = -pow(xi, -1, modulus)*lift_root(p, q, precision, 1, 1+a**p) % modulus
            S = lift_root(p, q, precision, 1, a+b)
            R = lift_root(p, q, precision, -pow(theta0, -1, q), a+c)
            assert (a**p+b**p+pow(c, p, modulus)) % modulus == 0
            assert (b+xi*c) % q**(p*h) == 0 and (b+xi*c) % q**(p*h+1)
            assert (S+theta*R) % q**h == 0 and (S+theta*R) % q**(h+1)
    for D in (1, 2, 3):
        modulus = p**D
        for g_b, g_c in product(range(D+1), repeat=2):
            rows = [(b, c) for b in range(0, modulus, p**g_b)
                    for c in range(0, modulus, p**g_c)]
            count = sum(p*b % modulus == p*c % modulus == 0
                        and (b-c) % modulus == p**(D-1) for b, c in rows)
            expected = (Fraction(0) if min(g_b, g_c) == D else
                        Fraction(1, p**(1+max(0, D-g_b-1)+max(0, D-g_c-1))))
            assert Fraction(count, len(rows)) == expected


if __name__ == "__main__":
    for p, points in [(5, [7, 24, -43, 50, 68, 74, 99, -76]),
                      (7, [-18, -49, 31, 68])]:
        samples = []
        for a, b in product(points, repeat=2):
            if a != b:
                for k in range(2, p-2, 2):
                    samples.append(ray_value(p, a, b, k))
        print("p", p, "individual ray and Kummer symbol comparisons", len(samples))
        left = ray_value(p, points[0], points[1], 2)
        right = ray_value(p, points[1], points[0], 2)
        print("marked pair in the two directions", left, right)
    for p in (7, 11, 37):
        check_cusp_ranks(p)
    print("contact order and rank", joint_contact())
    print("independent reconstruction of marked local data", check_reconstruction())
    check_depth_and_density()
    print("nine local multiplicity tests and finite cyclic density counts passed")
