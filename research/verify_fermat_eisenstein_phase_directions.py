"""Exact checks of the phase interpolation, cyclic valuations and fixed norm."""

from math import comb, prod

from flint import fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly
from sympy import factorint, primitive_root


def setup(p, ell, digits):
    modulus = ell**digits
    g = int(primitive_root(ell))

    def root_of_unity(order):
        residue = pow(g, (ell-1)//order, ell)
        return pow(residue, ell**(digits-1), modulus)

    xi = root_of_unity(p)
    omega = root_of_unity(3)
    delta = pow(omega, pow(p, -1, 3), modulus)
    return modulus, xi, omega, delta


def root_near(p, value, initial, modulus, digits):
    x = initial
    for _ in range(digits.bit_length()):
        error = pow(x, p, modulus)-value
        x = (x-error*pow(p*pow(x, p-1, modulus), -1, modulus)) % modulus
    assert (pow(x, p, modulus)-value) % modulus == 0
    return x


def valuation(value, ell, digits):
    for k in range(digits):
        if value % ell:
            return k
        value //= ell
    return digits


def check_phases(p, ell):
    digits = 6
    modulus, xi, omega, delta = setup(p, ell, digits)
    phi = lambda x, y: (x*x+x*y+y*y) % modulus
    for j, i in [(0, 0), (0, 1)]+[(1, i) for i in range(p)]:
        for depth in (1, 3):
            w = ell**depth
            x = pow(xi, j, modulus)*root_near(p, 1-omega**2*w, 1, modulus, digits)
            y = pow(xi, i, modulus)*root_near(p, 1+w, 1, modulus, digits)
            a, b = delta**2*x % modulus, delta*y % modulus
            assert (pow(a, p, modulus)+pow(b, p, modulus)+1) % modulus == 0
            assert valuation(phi(pow(b, p, modulus), 1), ell, digits) == depth
            for value, match in ((phi(a, b), i == j), (phi(a, 1), j == 0), (phi(b, 1), i == 0)):
                assert valuation(value, ell, digits) == (depth if match else 0)
            assert min(valuation(phi(b, 1), ell, digits), valuation(a+b+1, ell, digits)) == (
                depth if (i, j) == (0, 0) else 0)
    print("phase directions and the three quadratic forms", p, ell, p+2)


def check_interpolation():
    # Solve (3) over Z[omega] by expanding each unknown in (1, omega).
    p, order, degree = 5, 3, 7
    reps = [(1, 2), (0, 0)]
    powers = [(u, v) for u in range(p) for v in range(degree+1-u)]
    units = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]
    rows = []
    for j, i in reps:
        for k in range(order):
            coeffs = []
            for u, v in powers:
                terms = [comb(k, h)*prod(u-p*s for s in range(h))*prod(v-p*s for s in range(k-h))
                         for h in range(k+1)]
                coeffs.append(tuple(sum(t*units[h % 6][n] for h, t in enumerate(terms))
                                    for n in (0, 1)))
            for residue in range(p-1 if (j or i) else 1):
                real, imag = [], []
                for (u, v), (a, b) in zip(powers, coeffs):
                    exponent = (j*u+i*v) % p
                    sign = int(residue == exponent)-int(exponent == p-1)
                    real.extend((sign*a, -sign*b))
                    imag.extend((sign*b, sign*(a-b)))
                rows.extend((real, imag))
    matrix = fmpz_mat(rows)
    kernel, dimension = matrix.nullspace()
    assert dimension >= 2*(len(powers)-order*p)
    digits, ell = 8, 31
    modulus, xi, omega, _ = setup(p, ell, digits)
    coeffs = [(int(kernel[2*r, 0]), int(kernel[2*r+1, 0])) for r in range(len(powers))]
    assert any(a or b for a, b in coeffs)
    for scalar in range(p):
        j, i = scalar, 2*scalar % p
        for depth in (1, 2):
            w = ell**depth
            x = pow(xi, j, modulus)*root_near(p, 1-omega**2*w, 1, modulus, digits)
            y = pow(xi, i, modulus)*root_near(p, 1+w, 1, modulus, digits)
            value = sum((a+b*omega)*pow(x, u, modulus)*pow(y, v, modulus)
                        for (u, v), (a, b) in zip(powers, coeffs))
            assert value % ell**(order*depth) == 0
    print("exact interpolation kernel", matrix.nrows(), matrix.ncols(), dimension)


def fixed_norm(p, ell):
    phi = fmpz_poly([1]*p)
    x = fmpz_poly([0, 1])
    roots = [x**i for i in range(p)]
    eta = roots[-1]-1
    folded = (eta**p-1) % phi
    for i in range(p):
        for j in range(i+1, p):
            q = eta**2-eta*(roots[i]+roots[j])+roots[2*i % p]-roots[(i+j) % p]+roots[2*j % p]
            folded = folded*q % phi
    result = int(phi.resultant(folded))**2
    assert result % p and result <= 4**(2*(p-1)*p*p)
    # Compute the unfactored resultant at every base embedding into F_ell.
    ctx = fmpz_mod_poly_ctx(ell)
    t = ctx.gen()
    numerator = t**(2*p)+t**p+1
    z = pow(int(primitive_root(ell)), (ell-1)//p, ell)
    direct = 1
    for k in range(1, p):
        h = (pow(z, -k, ell)-1) % ell
        polynomial = (t+h)**p-t**p-1
        direct = direct*int(polynomial.resultant(numerator)) % ell
    assert result % ell == direct
    return result


def check_cyclic_orders():
    p, ell, digits = 37, 223, 6
    modulus = ell**digits
    xi = pow(60, ell**(digits-1), modulus)
    eta = pow(xi, -1, modulus)-1
    d = 38
    for _ in range(digits.bit_length()):
        error = pow(d+eta, p, modulus)-pow(d, p, modulus)-1
        derivative = p*(pow(d+eta, p-1, modulus)-pow(d, p-1, modulus))
        d = (d-error*pow(derivative, -1, modulus)) % modulus
    z = pow(d, p, modulus)
    theta = pow(z % ell, ell**(digits-1), modulus)
    assert valuation(z*z+z+1, ell, digits) == 1
    rotate = lambda x: -pow(1+x, -1, modulus) % modulus
    for x, expected in ((theta+ell**3, [1, 1, 1]), (z+ell**3, [1, 1, 3])):
        for _ in range(3):
            a, b, c = -x-1, x, 1
            u, v, w = b-z*c, c-z*a, a-z*b
            assert sorted(valuation(y, ell, digits) for y in (u, v, w)) == expected
            assert (u*u+u*v+v*v-(z*z+z+1)*(b*b+b*c+c*c)) % modulus == 0
            x = rotate(x)
    print("all three rotations at the fixed Q prime", p, ell)


def check_ramified_inputs():
    # At p the local phase is zero and taking the p-th power adds one.
    for p in (7, 37):
        digits = 8
        modulus = p**digits
        g = int(primitive_root(p))
        delta = pow(pow(g, (p-1)//3, p), p**(digits-1), modulus)
        omega = pow(delta, p, modulus)
        for r in (1, 3):
            b = delta*(1+p**r)
            value = -1-pow(b, p, modulus)
            a = delta**2 % modulus
            for k in range(2, digits):
                step = (pow(a, p, modulus)-value) % modulus
                assert step % p**k == 0
                a -= p**(k-1)*(step//p**k * pow(pow(a, p-1, p), -1, p) % p)
            assert (pow(a, p, modulus)-value) % modulus == 0
            assert valuation(pow(b, p, modulus)-omega, p, digits) == r+1
            assert valuation(a*a+a+1, p, digits) == valuation(b*b+b+1, p, digits) == r
        a = root_near(p, -2, 1, 3**digits, digits)
        assert valuation(a*a+a+1, 3, digits) == 1 and (a+2) % 3 == 0
    print("zero phases above p and 3 verified")


def check_reconstruction():
    def multiply(x, y):
        a, b = x
        c, d = y
        return a*c-b*d, a*d+b*c-b*d

    def conjugate(x):
        a, b = x
        return a-b, -b

    def norm(x):
        return multiply(x, conjugate(x))[0]

    # This integer triple tests the reconstruction independently of FLT.
    a, b, c = 11, 9, 1
    gamma, u, v = (2, -1), (4, 1), (5, 2)
    assert multiply(gamma, u) == (b, -c)
    assert multiply(gamma, v) == (a+c, c)
    k = (a+b+c)//norm(gamma)
    m, n = multiply(u, conjugate(v))
    assert (norm(v)+m, norm(u)+m, -n) == (k*a, k*b, k*c)
    assert norm((m, n)) == norm(u)*norm(v)
    assert (a*a+a*b+b*b)//norm(gamma) == norm(u)+norm(v)+m+n
    print("Eisenstein reconstruction", "G", norm(gamma), "k", k)


def check_fixed_cutoff(result):
    p, ell, digits = 37, 223, 3
    modulus, xi, _, delta = setup(p, ell, digits)
    roots = [pow(xi, k, modulus) for k in range(p)]
    shifts = [(delta*x+delta**2*y) % modulus for x in roots for y in roots]
    values = [valuation(z-1+h, ell, digits) for z in roots[1:] for h in shifts]
    assert len(values) == 49284 and values.count(1) == 231 and max(values) == 1
    assert result % ell**462 == 0 and result % ell**463 != 0
    print("local bound at 223", max(values), "fixed integer valuation", 2*sum(values))


if __name__ == "__main__":
    for prime, ell in ((5, 31), (7, 43), (17, 103), (37, 223)):
        check_phases(prime, ell)
    check_interpolation()
    check_cyclic_orders()
    check_ramified_inputs()
    check_reconstruction()
    for prime, ell in ((5, 101), (7, 113), (11, 110023), (37, 371333)):
        result = fixed_norm(prime, ell)
        assert result % ell != 0
        if prime == 37:
            check_fixed_cutoff(result)
        if prime <= 7:
            print("fixed rational integer factors", prime, factorint(result))
        else:
            print("fixed rational integer", prime, "bits", result.bit_length())
