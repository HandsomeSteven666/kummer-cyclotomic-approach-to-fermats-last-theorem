"""Recompute the phase identities and the central fibre's local coefficients."""

from math import comb, prod

from flint import fmpz_mod_poly_ctx
from sympy import nthroot_mod

from verify_effective_cross_gauss import residue_index
from verify_real_norm_digit import layer_three_radicals
from verify_side_angular_ray_and_branch_transfer import lift_simple_root
from verify_side_linear_branch_reciprocity import valuation


def check_phase(ell, top, alpha, root, phase, weight, original=False):
    p, e = 5, 4
    precision = weight + 2
    modulus = ell**precision
    zeta = lift_simple_root(
        pow(top, p**2, ell), lambda z: z**p-1, lambda z: p*z**e, ell, precision
    )
    lam = (1-zeta) % modulus
    inv_lam = pow(lam, -1, modulus)
    coefficients = [
        comb(p, j) * (1-pow(zeta, p-j, modulus)) * pow(lam, j-p, modulus)
        for j in range(1, p)
    ] + [1]
    alpha = lift_simple_root(
        alpha, lambda t: sum(coef*t**i for i, coef in enumerate(coefficients)),
        lambda t: sum(i*coefficients[i]*t**(i-1) for i in range(1, p)),
        ell, precision,
    )
    z_alpha = (1 + lam*alpha) % modulus
    B = zeta * pow(z_alpha, -p, modulus) % modulus
    k = p * B * pow(lam, e, modulus) % modulus
    ring = fmpz_mod_poly_ctx(modulus)
    Z = ring([0, 1])
    psi = 1 - sum(
        comb(p, j) * pow(B, j, modulus) * (lam-Z)**(p-j) * Z**(p*(j-1))
        for j in range(1, p+1)
    )
    derivative = psi.derivative()
    root = z_alpha if original else lift_simple_root(
        root, lambda u: int(psi(u)), lambda u: int(derivative(u)), ell, precision
    )
    assert psi(root) == 0
    z = (root + ell**weight) % modulus
    c = z * inv_lam % modulus
    D = (1-c) % modulus
    F_at_root = (root-lam-B*pow(root, p, modulus)) * inv_lam % modulus
    F = lift_simple_root(
        F_at_root*pow(zeta, -phase, ell) % ell,
        lambda t: t**p+D**p+c**p, lambda t: p*t**e, ell, precision,
    )
    assert all(t % ell for t in (c, D, F, F+c, D+F))
    x_phases = [(D+pow(zeta, i, modulus)*F) % modulus for i in range(p)]
    lines = [(zeta+lam*t) % modulus for t in x_phases]
    w_rows = [
        (1 - B*pow(lam, e, modulus)*prod(x_phases[:i]+x_phases[i+1:])) % modulus
        for i in range(p)
    ]
    assert prod(w_rows) % modulus == int(psi(z))
    w = z-1
    assert (prod(lines) + w**p + (1+w)**p - (zeta+w)**p) % modulus == 0
    for i in range(p):
        assert (lam*x_phases[i]*w_rows[i] - lines[i] - B*(z**p-z_alpha**p)) % modulus == 0
    assert valuation(w_rows[phase], ell) == weight
    assert all(w_rows[i] % ell for i in range(p) if i != phase)

    radicand = -zeta*pow(lam,e,modulus)*pow(x_phases[phase],-1,modulus) % modulus
    rho = lift_simple_root(
        z_alpha*pow(c,-1,ell) % ell,
        lambda t: t**p-radicand, lambda t: p*t**e, ell, precision,
    )
    zeta_roots = [pow(zeta,i,modulus)*rho % modulus for i in range(p)]
    linear_A = [(1-lam*pow(r,-1,modulus)) % modulus for r in zeta_roots]
    linear_C = [(1-c*pow(z_alpha,-1,modulus)*r) % modulus for r in zeta_roots]
    assert (zeta*prod(linear_A)-lines[phase]) % modulus == 0
    assert prod(linear_C) % modulus == w_rows[phase]
    for r, A, C in zip(zeta_roots, linear_A, linear_C):
        assert (lam*z_alpha*C + r*z_alpha*A + r*(z-z_alpha)) % modulus == 0
    assert valuation(linear_C[0],ell) == weight
    assert all(u % ell for u in linear_C[1:])
    if original:
        assert valuation(z-z_alpha, ell) == weight
        assert lines[phase] % ell**weight == 0
        assert all(lines[i] % ell for i in range(p) if i != phase)
        assert linear_A[0] % ell**weight == 0
        assert all(u % ell for u in linear_A[1:])
    else:
        assert lines[0] % ell and (z-z_alpha) % ell
        assert phase == 0
        for target in ((F+c) % modulus, p*(D+F) % modulus):
            radical = int(nthroot_mod(target % ell, p, ell))
            n = lift_simple_root(
                radical, lambda t: t**p-target, lambda t: p*t**e, ell, precision
            )
        R = -c * pow(n, -1, modulus) % modulus
        assert (w_rows[0] - 1 + k*R**p) % modulus == 0


def tame_depth(poly, p):
    return min(
        ((p-1)**2*valuation(int(coef), p)+i
         for i, coef in enumerate(poly.coeffs()) if coef),
        default=float("inf"),
    )


def check_local_coefficients(p):
    e, precision = p-1, 5
    ring = fmpz_mod_poly_ctx(p**precision)
    pi = ring([0, 1])
    relation = sum(comb(p, i+1)*pi**(e*i) for i in range(p))
    lam = -(pi**e)
    zeta = 1 - lam
    steps = (e**2 * precision).bit_length() + 1

    def inverse(unit):
        value = ring([pow(int(unit[0]), -1, p)])
        for _ in range(steps):
            value = (value*(2-unit*value)) % relation
        assert (value*unit) % relation == 1
        return value

    z_alpha = 1 + pi**p
    B = (zeta * pow(inverse(z_alpha), p, relation)) % relation
    zetas = [pow(zeta, i, relation) for i in range(p)]
    assert tame_depth((B-zeta) % relation, p) == p*e+1
    for rho in range(p):
        w = rho*pi**p
        z = 1+w
        delta = (zeta-B*pow(z, p, relation)) % relation
        assert tame_depth(delta, p) >= p*e+1
        error = (pow(w+delta,p,relation)-pow(w,p,relation)) % relation
        assert tame_depth(error,p) >= p**2+2*e**2
        slope = p*(pow(w,e,relation)+pow(1+w,e,relation)-pow(zeta+w,e,relation))
        assert tame_depth((pi**p*slope+pi**(p**2)) % relation, p) > p**2

    for j in range(2,p):
        z_j = inverse(sum(zetas[:j]))
        d0 = (lam*inverse(z_j)-1+B*pow(z_j,e,relation)) % relation
        assert tame_depth(d0,p) == e
        error = (d0 - ((j-1)*pow(2,-1,p) % p)*lam) % relation
        assert tame_depth(error,p) >= 2*e
        center = z_j
        for _ in range(steps):
            value = (lam-center+B*pow(center,p,relation)) % relation
            derivative = (-1+p*B*pow(center,e,relation)) % relation
            center = (center-value*inverse(derivative)) % relation
        assert (lam-center+B*pow(center,p,relation)) % relation == 0
        assert tame_depth((center-z_j) % relation,p) == e
        center_inv = inverse(center)
        f0 = (1-pow(1-lam*center_inv,p,relation)) % relation
        assert tame_depth(f0,p) == e*(p+1)
        fprime = (-p*lam*center_inv**2*pow(1-lam*center_inv,e,relation)) % relation
        expected = (j*j*pi**(p*e)) % relation
        assert tame_depth((fprime+expected) % relation,p) > p*e
    return p, p-2


def check_phase_coefficients(p):
    modulus = p*p
    teichmuller = [pow(i,p,modulus) for i in range(p)]
    coefficients = []
    for i in range(p):
        projected = sum(
            (-1)**m * comb(r,m)
            * (teichmuller[(i*r+m) % p] - teichmuller[(i*(r-1)+m) % p])
            for r in range(1,p) for m in range(r+1)
        ) % modulus
        assert projected % p == 0
        coefficients.append(projected//p)
    assert sum(coefficients) % p == 1
    if p == 5:
        assert coefficients == [0,0,0,0,1]


if __name__ == "__main__":
    count = 0
    for ell, top, alpha in ((62501,19369,23293),(73751,44465,58401)):
        for phase in range(5):
            for weight in (1,3):
                check_phase(ell,top,alpha,None,phase,weight,original=True)
                count += 1
    for ell,top,alpha,root,value in ((9001,6181,756,5528,84),
                                     (28751,133,15112,3864,114),
                                     (105251,92549,61838,31917,114)):
        radical = layer_three_radicals(5,ell,top)[0]
        assert residue_index(ell,125,top,radical) == value and value % 5
        for weight in (1,2,5):
            check_phase(ell,top,alpha,root,0,weight)
            count += 1
    first, wild = zip(*(check_local_coefficients(p) for p in (5,7,11,13,17)))
    for p in (5,7,11,13,17):
        check_phase_coefficients(p)
    print(f"checked {count} phase lifts, {sum(first)} tame tests, {sum(wild)} wild centres")
