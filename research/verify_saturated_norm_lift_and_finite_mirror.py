"""Exact finite checks of the ideal correction, character projection, and mirror generator."""

from math import gcd
from random import Random

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import Matrix, Poly, Symbol, eye, isprime, primitive_root
from sympy.matrices.normalforms import hermite_normal_form


def valuation(value, p):
    value = abs(int(value))
    assert value
    result = 0
    while value % p == 0:
        value //= p
        result += 1
    return result


def check_norm_ideals():
    rng = Random(14903)
    count = 0
    for p in (5, 7, 11, 13, 17, 19):
        weights = [1 - p*i for i in range(p)]
        for _ in range(40):
            a = rng.randrange(-10, 11)
            bs = [rng.randrange(-8, 9) for i in range(p)]
            vs = [a + bs[i] - bs[i-1] for i in range(p)]
            corrector = a - sum(bs) + p*rng.randrange(-7, 8)
            assert sum(vs) == p*a
            for k in range(p):
                lifted = sum(weights[i]*vs[(k-i) % p] for i in range(p))
                assert (lifted-p*corrector) % (p*p) == 0
                count += 1
    return count


def check_character_projection():
    rng = Random(61277)
    count = 0
    for p in (5, 7, 11, 13, 17, 19):
        mod = p*p
        lifts = {a: pow(a, p, mod) for a in range(1,p)}
        for t in range(2, p-1, 2):
            d = t-1
            for _ in range(15):
                coordinates = {a: rng.randrange(mod) for a in lifts}
                # Twisting the argument takes sigma_a^{-1}P and conjugates the root of unity.
                galois = sum(pow(wa, d, mod)*wa*coordinates[pow(a,-1,p)]
                             for a,wa in lifts.items())
                radical = sum(pow(wa,-t,mod)*coordinates[a] for a,wa in lifts.items())
                assert (galois-radical) % mod == 0
                count += 1
    return count


def check_nonsplit_transfer():
    count = 0
    restricted_zero = []
    for p in (5,7,11):
        pp = p*p
        for l in (p*i+1 for i in range(2,50,2) if i % p):
            if not isprime(l):
                continue
            prime_root = pow(int(primitive_root(l)), (l-1)//p,l)
            ring = fmpz_mod_poly_ctx(l)
            modulus = ring.gen()**p - prime_root
            assert modulus.is_irreducible()
            extension = fq_default_ctx(modulus=modulus,var="a")
            z2 = extension.gen()
            z1 = z2**p
            roots = [z2**j for j in range(pp)]
            for a in (2,3,4):
                def unit(z):
                    return (1-z**a)/(1-z)

                v = unit(z2)
                d = roots.index(v**((l**p-1)//pp))
                repeated = extension.one()
                for i in range(p):
                    conjugate = unit(z2**pow(1+p,i,pp))
                    repeated *= conjugate**((1-p*i) % pp)
                restricted = roots.index(repeated**((l**p-1)//pp))
                assert restricted == p*d % pp
                assert z1**d == unit(z1)**((l-1)//p)
                if restricted == 0 and d:
                    restricted_zero.append((p,l,a,d))
                count += 1
    assert restricted_zero
    return count, restricted_zero


def evaluate(poly, mat):
    result = mat*0
    for c in poly.all_coeffs():
        result = result*mat + int(c)*eye(2)
    return result


def check_kernel(p, r, e, a, max_order=25000):
    var = Symbol("T")
    # These polynomials satisfy f(p)=p^e exactly; the constant is chosen accordingly.
    const = p**e - (a+1)*p*p
    if const == 0:
        return None
    f = Poly(var**2 + a*p*var + const,var)
    companion = Matrix([[0,-const],[1,-a*p]])
    relative_degree = p**(r-1)
    omega_matrix = (eye(2)+companion)**relative_degree - eye(2)
    det = int(omega_matrix.det())
    if det == 0:
        return None
    primary_order = p**valuation(det,p)
    if primary_order > max_order:
        return None
    hnf = hermite_normal_form(omega_matrix.row_join(primary_order*eye(2)))
    h11, h12, h22 = int(hnf[0,0]), int(hnf[0,1]), int(hnf[1,1])
    assert h11*h22 == primary_order

    def reduce(x, y):
        quotient, y0 = divmod(int(y), h22)
        return (int(x)-quotient*h12) % h11, y0

    # Independently enumerate the actual kernel of T-p on the p-primary lattice quotient.
    kernel = {(x,y) for x in range(h11) for y in range(h22)
              if reduce(-p*x-const*y,x-(a+1)*p*y) == (0,0)}
    k = min(e,r)
    assert len(kernel) == p**k
    omega_p = (1+p)**relative_degree-1
    f_div = (f-Poly(p**e,var)).exquo(Poly(var-p,var))
    # Evaluate the divided difference of Omega at the companion matrix by an exact geometric sum.
    power_sum = eye(2)*0
    m = eye(2)+companion
    for j in range(relative_degree):
        power_sum = power_sum*m + (1+p)**j*eye(2)
    gen_mat = (omega_p//p**k)*evaluate(f_div,companion) - (p**e//p**k)*power_sum
    gen = reduce(*gen_mat[:,0])
    orbit = {reduce(i*gen[0],i*gen[1]) for i in range(p**k)}
    assert orbit == kernel
    assert gcd(primary_order,p) == p
    return len(kernel), primary_order


if __name__ == "__main__":
    print(f"Split valuation coordinates checked: {check_norm_ideals()}")
    print(f"Teichmueller projections checked modulo p^2: {check_character_projection()}")
    transferred, examples = check_nonsplit_transfer()
    print(f"Nonsplit finite-field transfers: {transferred}; {len(examples)} nonzero invisible after restriction")
    print(f"First nonzero example (p, ell, unit index, digit): {examples[0]}")
    results = []
    for prime in (3,5,7):
        for level in range(1,5):
            for depth in range(1,6):
                result = check_kernel(prime,level,depth,2)
                if result:
                    results.append(result)
    print(f"Finite ideal-class module models checked: {len(results)}")
    print(f"Largest module order {max(a for k,a in results)}, largest kernel {max(k for k,a in results)}")
