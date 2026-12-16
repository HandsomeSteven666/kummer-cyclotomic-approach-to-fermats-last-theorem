"""Check the central cofactor's selected norms and their first Artin digit."""

from math import comb

from flint import fmpz_mod_poly_ctx

from verify_side_angular_ray_and_branch_transfer import lift_simple_root
from verify_side_linear_branch_reciprocity import local_branch, p_local_roots, valuation


def check_branch(ell, top, alpha, side, phase, weight):
    p, e = 5, 4
    modulus, zeta, v, n, (a, b, c) = local_branch(
        p, ell, top, alpha, side, weight, phase
    )
    lam = (1 - zeta) % modulus
    inv_lam = pow(lam, -1, modulus)
    coeffs = [
        comb(p, j) * (1 - pow(zeta, p-j, modulus)) * pow(lam, j-p, modulus)
        for j in range(1, p)
    ] + [1]
    alpha = lift_simple_root(
        alpha,
        lambda t: sum(coef * t**i for i, coef in enumerate(coeffs)),
        lambda t: sum(i * coeffs[i] * t**(i-1) for i in range(1, p)),
        ell,
        weight + 2,
    )
    A = (inv_lam + 2*alpha) % modulus
    C = (inv_lam + alpha) % modulus
    H = p * zeta * inv_lam % modulus
    k = H * pow(C, -p, modulus) % modulus
    D, F, M_D, M_F = (a, b, -1, v) if side == "a" else (b, a, v, -1)
    eta = lift_simple_root(
        -n * pow(M_D, -1, ell) % ell,
        lambda t: t**p - H, lambda t: p*t**e, ell, weight + 2,
    )
    theta = lift_simple_root(
        M_F * pow(M_D, -1, ell) % ell,
        lambda t: t**p - A, lambda t: p*t**e, ell, weight + 2,
    )
    R = -c * pow(n, -1, modulus) % modulus
    x, y = D + c, F + c
    X = (n + eta*M_D) % modulus
    V = (M_F - theta*M_D) % modulus
    Z = (M_D**e - eta*pow(C, -1, modulus)*R) % modulus
    X0 = (n**p + H*x) % modulus
    Y0 = (y - A*x) % modulus
    Q = (x**e - k*R**p) % modulus
    line = (D + zeta*c + lam*F) % modulus
    assert (X0 - p*inv_lam*line) % modulus == 0
    assert (-2*C*M_D*Z - 2*R*X - Y0 + X0*pow(p, -1, modulus)) % modulus == 0
    for variable, step, norm in (
        (X, eta*M_D, X0),
        (V, -theta*M_D, Y0),
        (Z, -eta*pow(C, -1, modulus)*R, Q),
    ):
        product = 1
        for j in range(p):
            value = (variable + (pow(zeta, j, modulus)-1)*step) % modulus
            product = product * value % modulus
            if j:
                assert value % ell != 0
        assert product == norm
    assert all(valuation(z, ell) == weight for z in (line, X, Z, Q))
    assert V % ell**weight == 0
    assert (y**e - k*R**p) % ell != 0
    p_is_residue = pow(p, (ell-1)//p, ell) == 1
    assert (phase % p == 0) == p_is_residue


def check_kummer_depths(p):
    e = p - 1
    ring = fmpz_mod_poly_ctx(p)
    t = ring([0, 1])
    cube = t**3
    unit = ring([(-1)**i * (comb(p, i+1)//p) for i in range(3)])
    inverse = 1 - pow(2, -1, p)*t - pow(12, -1, p)*t**2
    assert (unit * inverse) % cube == ring([1])
    j = 3*pow(2, -1, p) % p
    assert (inverse*(1-t) - (1-t)**j*(1+pow(24, -1, p)*t**2)) % cube == 0
    lam = -(t**e)
    for rho in range(1, p):
        relative_root = rho * (1 + lam * pow(2*e, -1, p))
        assert (relative_root**e - 1 - lam*pow(2, -1, p)) % t**(e+1) == 0
        w = lam * t * relative_root
        diff = (1 + 2*w - (1-2*rho*t)**p) % t**(2*e+2)
        assert diff == (rho*pow(e, -1, p)) * t**(2*e+1)
    return e


def cyclotomic_depth(poly, p):
    return min(
        ((p-1)*valuation(int(coef), p)+i for i, coef in enumerate(poly.coeffs()) if coef),
        default=float("inf"),
    )


def check_norm_digit(p, h, n_unit):
    e = p - 1
    modulus = p**(h+4)
    ring = fmpz_mod_poly_ctx(modulus)
    lam = ring([0, 1])
    relation = ring([(-1)**i * comb(p, i+1) for i in range(p)])
    zeta = 1 - lam
    _, n, (a, b, c) = p_local_roots(p, h, n_unit, h+4)
    R = -c//n
    assert n*R == -c
    U_a = pow(R, p, modulus) * pow(a+c, -e, modulus) % modulus
    U_b = pow(R, p, modulus) * pow(b+c, -e, modulus) % modulus
    delta = (U_a - U_b) % modulus
    g = (c//p**h) * pow(a, -1, p) % p

    # Each root has k_alpha congruent to p*zeta*lambda**e through weight one
    # at depth p**2. Use the unexpanded cyclotomic product in the projection.
    pieces, nu_pieces = ring([0]), ring([0])
    for j in range(1, p):
        teich = pow(j, p**(h+4), modulus)
        z = zeta**j % relation
        weight = pow(teich, -1, modulus)
        pieces += weight * p * z * ((1-z)**e % relation)
        nu_pieces += weight * z
    nu = (pow(e, -1, modulus) * nu_pieces) % relation
    trace_log_projection = (-delta * pieces) % relation
    assert cyclotomic_depth(nu, p) == 1
    assert cyclotomic_depth(trace_log_projection, p) == (h+2)*e+1
    error = (-e * trace_log_projection - p**(h+2)*e*g*nu) % relation
    assert cyclotomic_depth(error, p) >= (h+3)*e+1


if __name__ == "__main__":
    cases = ((6837251, 5638178, 68333, "a", 100),
             (23874251, 15883591, 9421660, "b", 0),
             (62501, 19369, 23293, "a", 38),
             (73751, 44465, 58401, "b", 29))
    for case in cases:
        for weight in (1, 2, 5):
            check_branch(*case, weight)
    depths = sum(check_kummer_depths(p) for p in (5, 7, 11, 13, 17, 19, 23))
    digits = 0
    for p in (5, 7, 11):
        for h in (4, 5):
            for n_unit in (1, 2, p-1):
                check_norm_digit(p, h, n_unit)
                digits += 1
    print(f"checked {3*len(cases)} branch lifts, {depths} tame roots, {digits} norm digits")
