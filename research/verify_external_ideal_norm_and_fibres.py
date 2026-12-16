"""Exact checks of both Barlow norm polynomials and the wild fibre expansion."""

from math import comb

from flint import fmpz_mod_poly_ctx
from sympy import Poly, cyclotomic_poly, discriminant, isprime, nthroot_mod, resultant, symbols

from verify_marked_norm_fibers import lift_simple_root, root_mod_prime
from verify_fermat_linear_root_sum import power_root
from verify_fermat_ordinary_coordinate_characters import CyclotomicRing


def fibre(u, z, p, modulus):
    return (pow(u-z, p, modulus) + pow(1-z, p, modulus) + pow(z, p, modulus)) % modulus


def fibre_derivative(u, z, p, modulus):
    return p*(-pow(u-z, p-1, modulus) - pow(1-z, p-1, modulus) + pow(z, p-1, modulus)) % modulus


def coefficients(s, p, modulus):
    return [(-(-1)**i*comb(p, i)*(pow(s, p-i, modulus)+1) - (i == p)) % modulus
            for i in range(1, p+1)]


def norm_value(Y, xi, p, gamma, modulus):
    # B=v=1 in these local models. Avoid division by a possibly vanishing Z.
    z = ((1-xi)*gamma - pow(Y, p, modulus))*pow(2*gamma, -1, modulus) % modulus
    value = 0
    for coefficient in reversed(coefficients(-xi, p, modulus)):
        value = (value*z+coefficient) % modulus
    return pow(2*gamma, p-1, modulus)*value % modulus


def find_branch(p, gamma, central):
    for k in range(2, 6000, 2):
        ell = 1 + k*p*p
        if not isprime(ell):
            continue
        xi2 = root_mod_prime(p*p, ell)
        xi = pow(xi2, p, ell)
        ring = fmpz_mod_poly_ctx(ell)
        poly = ring(coefficients(-xi, p, ell))
        roots = [0] if central else [int(z) for z, mult in poly.roots() if mult == 1]
        for z in roots:
            target = gamma*(1-xi-2*z) % ell
            if not target or pow(target, (ell-1)//p, ell) != 1:
                continue
            n = int(nthroot_mod(target, p, ell))
            # Compare the actual resultant with the evaluation formula.
            X = ring([0, 1])
            for Y in (0, n, 7):
                linear = pow(Y, p, ell)-gamma*(1-xi-2*X)
                assert int(poly.resultant(linear)) == norm_value(Y, xi, p, gamma, ell)
            return ell, xi2, z, n
    raise AssertionError("No suitable simple marked branch")


def tame_checks(p, gamma, central):
    ell, residue_xi2, z0, n0 = find_branch(p, gamma, central)
    for w in (1, 2, 3):
        digits = p*w+2 if central else w+2
        modulus = ell**digits
        xi2 = lift_simple_root(residue_xi2, p*p, 1, ell, digits)
        xi = pow(xi2, p, modulus)
        m = -xi2+ell**w
        u = pow(m, p, modulus)
        V = (u+xi) % modulus
        assert V % ell**w == 0 and V % ell**(w+1)
        z = z0
        for j in range(1, digits):
            mod = ell**(j+1)
            z = (z-fibre(u, z, p, mod)*pow(fibre_derivative(u, z, p, mod), -1, mod)) % mod
        a, b, c = u-z, 1-z, z
        assert fibre(u, z, p, modulus) == 0
        n = lift_simple_root(n0, p, gamma*(a+b), ell, digits)
        assert norm_value(0, xi, p, gamma, modulus) == -pow(gamma*(1-xi), p-1, modulus) % modulus
        if central:
            assert c % ell**w == 0 and c % ell**(w+1)
            assert (a+xi*b) % ell**(p*w) == 0 and (a+xi*b) % ell**(p*w+1)
            assert norm_value(n, xi, p, gamma, modulus) % ell
        else:
            mod = ell**(w+1)
            base = norm_value(n, xi, p, gamma, mod)
            assert base % ell**w == 0 and c % ell
            first = norm_value(n+V, xi, p, gamma, mod)
            slope = (first-base)//ell**w % ell
            assert slope
            exceptional = -base//ell**w*pow(slope, -1, ell) % ell
            for t in (exceptional, exceptional+1, exceptional-1, 5):
                value = norm_value(n+t*V, xi, p, gamma, mod)
                assert value % ell**w == 0
                assert (value == 0) == (t % ell == exceptional)
    return ell


def wild_checks(p):
    # All e geometric roots at once in the reduced residue algebra.
    ctx = fmpz_mod_poly_ctx(p)
    x = ctx([0, 1])
    modulus = x**(p-1)-2
    zero, one = ctx(0), ctx(1)

    def mul(a, b):
        return tuple(sum((a[j]*b[k-j] for j in range(k+1)), zero) % modulus for k in range(3))

    def power(a, exponent):
        result = (one, zero, zero)
        for _ in range(exponent):
            result = mul(result, a)
        return result

    def sub(a, b):
        return tuple((v-w) % modulus for v, w in zip(a, b))

    B = ((1-2*x)*(x*x-x)*pow(6, -1, p)) % modulus
    w = (x, zero, B)
    other = sub((one, zero, zero), w)
    denominator = tuple(ctx((-1)**(j+1)*(comb(p, j)//p)) for j in (1, 2, 3))
    equation = mul(denominator, power(other, p))
    for j, scale in enumerate(denominator, start=1):
        diff = sub(power(other, j), power(w, j))
        shifted = (zero,)*(j-1) + tuple(scale*a for a in diff[:4-j])
        equation = sub(equation, shifted)
    assert equation == (zero, zero, zero)
    normalized = -2*B*(1-2*x).inverse_mod(modulus) % modulus
    frobenius_difference = (normalized.pow_mod(p, modulus)-normalized) % modulus
    assert frobenius_difference == -x*(3*x-1)*pow(3, -1, p) % modulus
    assert frobenius_difference.gcd(modulus) == one
    # Different labels, after the common scaling by pi, have root sets
    # j*(1-2*alpha). Check their polynomials by exact polynomial gcd.
    labelled = [((j-x)**(p-1)-2*(2*j)**(p-1)) for j in range(1, p)]
    for j, current in enumerate(labelled):
        assert all(current.gcd(previous) == one for previous in labelled[:j])
        assert all(current(k) != 0 for k in range(1, p))
    return p-1


def natural_norm_check(p, h, sign):
    e, H = p-1, p*h-1
    ring = CyclotomicRing(p, p**(H+7))
    xi = ring.monomial(1)
    pi = ring.add(ring.one, xi, -1)
    c = sign*p**h
    b = -power_root(1+c**p, p, H+7)
    t = (1+b)*pow(b+c, -1, ring.modulus) % ring.modulus
    z = ring.add(pi, ring.one, -t)
    z = ring.add((0,)*p, z, pow(2, -1, ring.modulus))
    # Direct Horner evaluation of -2^e*G((pi-t)/2), before dividing by pi^e.
    value = (0,)*p
    for i in range(p, 0, -1):
        sj = ring.add(ring.one, ring.monomial(p-i), (-1)**(p-i))
        value = ring.add(ring.mul(value, z), sj, -(-1)**i*comb(p, i))
        if i == p:
            value = ring.add(value, ring.one, -1)
    value = ring.add((0,)*p, value, -2**e)
    pi_power = ring.power(pi, e)
    central_term = ring.mul(xi, ring.power(pi, e-1))
    central = ring.add(pi_power, central_term, 1+b)
    assert ring.pi_valuation(ring.add(value, pi_power, -1)) == e*(H+1)-1
    assert ring.pi_valuation(ring.add(value, central, -1)) >= e*(H+1)


def rational_discriminant(p):
    X, T = symbols("X T")
    phi = cyclotomic_poly(p, X)
    e = p-1
    # Form R_1 directly by homogenizing each coefficient of G.
    R = 0
    for i in range(1, p+1):
        coefficient = -(-1)**i*comb(p, i)*((-X)**(p-i)+1)-int(i == p)
        R += coefficient * 2**(p-i) * (1-X-T)**(i-1)
    reduced = Poly(R, X).rem(Poly(phi, X)).as_expr()
    rational = Poly(resultant(phi, reduced, X), T)
    assert rational.is_monic and rational.degree() == e*e
    disc = int(discriminant(rational.as_expr(), T))
    expected = e*(e*e-1)
    assert disc % p**expected == 0 and (disc//p**expected) % p
    return expected


def least_external_primes(p, limit):
    first = {}
    for q in range(1+2*p*p, limit+1, 2*p*p):
        if not isprime(q):
            continue
        root = root_mod_prime(p, q)
        ctx = fmpz_mod_poly_ctx(q)
        for j in range(1, p):
            xi = pow(root, j, q)
            for residue, mult in ctx(coefficients(-xi, p, q)).roots():
                z = int(residue)
                for gamma in (1, p):
                    if gamma in first:
                        continue
                    target = gamma*(1-xi-2*z) % q
                    if target and pow(target, (q-1)//p, q) == 1:
                        first[gamma] = q, xi, z, int(mult)
        if len(first) == 2:
            break
    assert all(witness[3] == 1 for witness in first.values())
    return first


if __name__ == "__main__":
    for p in (5, 7, 11, 13):
        for gamma in (1, p):
            print("p, Barlow multiplier, central and external sample primes:",
                  p, gamma, tame_checks(p, gamma, True), tame_checks(p, gamma, False))
    print("Wild geometric roots checked:", sum(wild_checks(p) for p in (5, 7, 11, 13, 17, 19, 23, 37)))
    for p in (5, 7):
        print("Exact rational discriminant valuation:", p, rational_discriminant(p))
    for p in (5, 7, 11, 13, 17):
        for h in (2, 3, 4):
            for sign in (1, -2):
                natural_norm_check(p, h, sign)
    print("Unperturbed norm versus central generator: 30 checks")
    for p, bounds in ((37, (106783, 38333)), (59, (146203, 20887)), (67, (125693, 80803))):
        first = least_external_primes(p, max(bounds))
        assert (first[1][0], first[p][0]) == bounds
        print("First marks (q, xi, z, multiplicity), both cases:", p, first[1], first[p])
