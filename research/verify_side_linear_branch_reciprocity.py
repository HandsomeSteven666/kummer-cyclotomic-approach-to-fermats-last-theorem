"""Check side-line branch formulas, exceptional valuations, and a joint CRT model."""

from itertools import combinations, product
from math import comb, gcd

from flint import fmpz_mod_poly_ctx
from sympy import factorint, isprime, nthroot_mod
from sympy.ntheory.modular import crt

from verify_effective_cross_gauss import residue_index
from verify_real_norm_digit import layer_three_radicals
from verify_second_case_depth_four_lift import principal_pth_root
from verify_side_angular_ray_and_branch_transfer import lift_simple_root


def valuation(value, prime):
    assert value != 0
    depth = 0
    while value % prime == 0:
        value //= prime
        depth += 1
    return depth


def check_eisenstein_coefficients():
    count = 0
    for p in (5, 7, 11, 13, 17, 19, 23):
        e = p - 1
        ring = fmpz_mod_poly_ctx(p**2)
        uniformizer = ring([0, 1])
        relation = ring([(-1)**i * comb(p, i+1) for i in range(p)])
        zeta = 1 - uniformizer
        for j in range(1, p):
            numerator = (comb(p, j) * (1 - zeta**(p-j))) % relation
            depths = []
            for i, coefficient in enumerate(numerator.coeffs()):
                coefficient = int(coefficient)
                if coefficient:
                    depths.append(e*valuation(coefficient, p)+i)
            assert min(depths)-(p-j) == j
            count += 1
        difference = (p * (1-zeta**e) - uniformizer**p) % relation
        for i, coefficient in enumerate(difference.coeffs()):
            coefficient = int(coefficient)
            if coefficient:
                assert e*valuation(coefficient, p)+i >= p+1
    return count


def check_exceptional_valuations():
    count = 0
    for p in (5, 7, 11, 13, 17, 19, 23):
        for ell, v_mersenne in factorint(2**p-1).items():
            ell = int(ell)
            precision = p*v_mersenne+1
            modulus = ell**precision
            half = pow(2, -1, ell)
            zeta = lift_simple_root(half, lambda z: z**p-1,
                                    lambda z: p*z**(p-1), ell, precision)
            assert (2*zeta-1) % ell**v_mersenne == 0
            lam = (1-zeta) % modulus
            w = lift_simple_root(-half % ell,
                                 lambda x: x**p+(1+x)**p-(zeta+x)**p,
                                 lambda x: p*(x**(p-1)+(1+x)**(p-1)-(zeta+x)**(p-1)),
                                 ell, precision)
            a = (1+2*w)*pow(lam,-1,modulus) % modulus
            d = (-zeta-w)*pow(lam,-1,modulus) % modulus
            assert valuation(a, ell) == p*v_mersenne
            assert valuation(d, ell) == v_mersenne
            angular = (a//ell**(p*v_mersenne))*pow(d//ell**v_mersenne,-p,ell) % ell
            assert angular == -pow(p,-1,ell) % ell
            count += 1
    return count


def local_branch(p, ell, top, alpha, side, weight, fp):
    """Lift a noncuspidal root, then put the shared m at -1."""
    assert isprime(ell) and (ell-1) % p**3 == 0
    zeta_residue = pow(top, p**2, ell)
    assert zeta_residue != 1 and pow(zeta_residue, p, ell) == 1
    radical = layer_three_radicals(p, ell, top)[0]
    assert residue_index(ell, p**3, top, radical) == fp
    precision = weight+2
    modulus = ell**precision
    zeta = lift_simple_root(zeta_residue, lambda z: z**p-1,
                            lambda z: p*z**(p-1), ell, precision)
    lam = (1-zeta) % modulus
    s = (-zeta*pow(lam,-1,modulus)+ell**weight) % modulus
    u = lift_simple_root(alpha,
                         lambda t: (s-t)**p+t**p+(1-s+t)**p,
                         lambda t: p*(-(s-t)**(p-1)+t**(p-1)+(1-s+t)**(p-1)),
                         ell, precision)
    d, f, c = (s-u) % modulus, u, (1-s+u) % modulus
    assert all(z % ell for z in (d, f, c))
    assert ((d+zeta*c+lam*f)//ell**weight) % ell != 0
    assert (d+zeta*c+lam*f) % ell**weight == 0
    a, b = (d, f) if side == "a" else (f, d)
    roots = []
    for target in ((a+c) % modulus, (b+c) % modulus, p*s % modulus):
        residue = nthroot_mod(target % ell, p, ell)
        assert residue is not None and residue != 0
        roots.append(lift_simple_root(int(residue), lambda t: t**p-target,
                                      lambda t: p*t**(p-1), ell, precision))
    m, v, n = roots
    rescale = -pow(m, -1, modulus) % modulus
    v, n = v*rescale % modulus, n*rescale % modulus
    factor = pow(rescale, p, modulus)
    coords = tuple(t*factor % modulus for t in (a, b, c))
    assert (coords[0]+coords[2]) % modulus == -1 % modulus
    assert (coords[1]+coords[2]-v**p) % modulus == 0
    assert (p*(coords[0]+coords[1])-n**p) % modulus == 0
    assert sum(t**p for t in coords) % modulus == 0
    return modulus, zeta, v, n, coords


def p_local_roots(p, h, n_unit, precision):
    n = p**h*n_unit
    s = n**p//p

    def normalized(T):
        return sum(comb(p,j)//p*s**(j-1)*(-T)**(p-j) for j in range(1,p)) + s**(p-1)//p

    root = 1
    for k in range(1, precision+1):
        step = p**k
        target = p**(k+2)
        for digit in range(p):
            candidate = root+step*digit
            if (candidate**p - normalized(-1+n*candidate)) % target == 0:
                root = candidate
                break
        else:
            raise AssertionError((p, k))
    c = -n*root
    a = -1-c
    b = s-a
    assert valuation(c,p) == h
    v = principal_pth_root(b+c, p, precision+1)
    assert (v**p-b-c) % p**precision == 0
    assert (a**p+b**p+c**p) % p**precision == 0
    return v, n, (a, b, c)


def check_joint_models():
    p, h, p_precision = 5, 4, 8
    parameters = (
        (6837251, 5638178, 68333, "a", 100),
        (23874251, 15883591, 9421660, "b", 0),
    )
    count = 0
    for weights, n_unit in product(((1,2), (5,1), (3,5)), (1,2,4)):
        vp, np, coords_p = p_local_roots(p, h, n_unit, p_precision)
        branches = [
            local_branch(p,ell,top,alpha,side,weight,fp)
            for (ell,top,alpha,side,fp),weight in zip(parameters,weights)
        ]
        moduli = [4, p**(p_precision+1), *(row[0] for row in branches)]
        v, step_v = map(int, crt(moduli, [1, vp, *(row[2] for row in branches)]))
        v -= step_v
        assert v < 0 and gcd(v, step_v) == 1
        collision_modulus = abs(1+v**p)
        for prime in (2,p,*(row[0] for row in parameters)):
            while collision_modulus % prime == 0:
                collision_modulus //= prime
        moduli += [abs(v), collision_modulus]
        n, step_n = map(int, crt(moduli, [0,np,*(row[3] for row in branches),0,1]))
        n += step_n
        s = n**p//p
        assert (s-1-v**p) % 2 == 0 and s > abs(1+v**p)
        a,b,c = (s-1-v**p)//2, (s+1+v**p)//2, (-1+v**p-s)//2
        assert a+c == -1 and b+c == v**p and p*(a+b) == n**p
        assert all(gcd(x,y) == 1 for x,y in combinations((a,b,c),2))
        assert valuation(c,p) == h and (c//p**h)*pow(a,-1,p) % p == n_unit
        assert all((x-y) % p**p_precision == 0 for x,y in zip((a,b,c),coords_p))
        for par,row,weight in zip(parameters,branches,weights):
            ell,_,_,side,_ = par
            modulus,zeta,_,_,coords = row
            assert all((x-y) % modulus == 0 for x,y in zip((a,b,c),coords))
            d,f = (a,b) if side=="a" else (b,a)
            assert valuation(d+zeta*c+(1-zeta)*f,ell) == weight
        count += 1
    return count


def check_paired_norm_cubic():
    count = 0
    for p,h,n_unit in product((5,7,11), (4,5), (1,2,3)):
        v,n,(a,b,c) = p_local_roots(p,h,n_unit,3*h+3)
        s = n**p//p
        e, precision = p-1, 3*h+1
        modulus = p**precision
        x_a = c*pow(a,-1,modulus) % modulus
        x_b = c*pow(b,-1,modulus) % modulus
        wa, wb = b % modulus, -a*pow(v,-1,modulus) % modulus

        def norm_line(f):
            return sum(s**(e-j)*(f-c)**j for j in range(p)) % modulus

        def log_unit_increment(z):
            result = 0
            for j in range(1,6):
                divisor = p**valuation(j,p)
                result += (-1)**(j+1)*(z**j//divisor)*pow(j//divisor,-1,modulus)
            return result % modulus

        def weight_one_log(z):
            return sum((-1)**(j+1)*pow(j,p**(precision-1),modulus)
                       *z**j*pow(j,-1,modulus) for j in range(1,6) if j%p) % modulus

        ratio = norm_line(b)*wb*pow(norm_line(a)*wa,-1,modulus) % modulus
        assert ratio % p**(h-1) == 1
        observed = weight_one_log(x_a)-weight_one_log(x_b)
        observed -= p*pow(p*e+1,-1,modulus)*log_unit_increment(ratio-1)
        expected = 4*pow(3,-1,p)*pow(c//p**h*pow(a,-1,p), 3, p) % p
        assert observed % modulus == expected*p**(3*h)
        count += 1
    return count


if __name__ == "__main__":
    print(f"Checked {check_eisenstein_coefficients()} Eisenstein coefficients and "
          f"{check_exceptional_valuations()} nonunit branch valuations.")
    print(f"Checked {check_joint_models()} joint integer models with third digits 4 and 0.")
    print(f"Checked {check_paired_norm_cubic()} paired norm cubic coefficients.")
