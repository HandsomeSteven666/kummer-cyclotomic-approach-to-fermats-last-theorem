"""Exact checks for the common cofactor norm and its auxiliary forms."""

from math import gcd, isqrt

from sympy import Matrix, Poly, resultant, symbols


def check_polynomial_identities():
    z, lam = symbols("z lam")
    Z, L = (Poly(t, z, lam) for t in (z, lam))
    one = Poly(1, z, lam)
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
    powers = [3*one, one, one - 2*(Z-L)]
    psi = [2*one, one]
    b = [0*one, one]
    for n in range(2, max(primes)+1):
        psi.append(psi[-1] - Z*psi[-2])
        b.append(b[-1] - Z*b[-2])
        if n >= 3:
            powers.append(powers[-1] - (Z-L)*powers[-2] - L*powers[-3])

    # Elementary symmetric functions of the squares of the three cubic roots.
    e1, e2, e3 = one-2*(Z-L), (Z-L)**2+2*L, L**2
    complete = [one]
    for n in range(1, (max(primes)-5)//2+1):
        h = e1*complete[n-1]
        if n >= 2:
            h -= e2*complete[n-2]
        if n >= 3:
            h += e3*complete[n-3]
        complete.append(h)

    for p in primes:
        m = (p-1)//2
        power = powers[p]
        assert power.eval(lam, 0) == psi[p].eval(lam, 0)
        assert power.diff(lam) == -p*Z*complete[m-2]
        assert power.diff(lam).eval(lam, 0) == (-p*Z*b[p-3]).eval(lam, 0)
        assert abs(resultant(psi[p].as_expr(), (Z*b[p-3]).as_expr(), z)) == 1
        complementary = (psi[p] - power).exquo(p*Z*L)
        assert complementary.total_degree() == m-2
        assert complementary.degree(lam) == m-2
        assert complementary.coeff_monomial(lam**(m-2)) == 1
        assert complementary.eval(lam, 0) == b[p-3].eval(lam, 0)
        if p >= 7:
            # Leading coefficient after substituting Z=1/kappa, Y=T/kappa.
            top = Poly(sum(coef*lam**ell for (j,ell),coef in complementary.terms()
                           if j+ell == m-2), lam)
            numerator = Poly((-1)**m*(1-(1-lam)**(m-1)), lam)
            assert top == numerator.exquo(Poly(lam, lam))
            reduced = top.set_modulus(p)
            assert reduced.degree() == m-2 and reduced.gcd(reduced.diff()).degree() == 0
            assert reduced.eval(0) and reduced.eval(1)
        # Norm polynomials on a nonzero branch, also evaluated at all the cubic roots.
        if p <= 13:
            norm_poly = Poly(resultant(psi[p].as_expr(), complementary.as_expr(), z), lam)
            assert norm_poly.degree() == m*(m-2) and abs(norm_poly.eval(0)) == 1
        if p == 11:
            check_split_cubic_mod_prime_square(psi[p], complementary, norm_poly, z, lam)

        for delta, u, w in ((1, 2, p), (p, 2*p, 3)):
            h, k = u**(p-3)//delta, w**3
            coeffs = [0]*m
            for (j, ell), coef in power.terms():
                num = int(coef)*h**j*k**(m-j-ell)
                den = u**(2*ell)
                assert num % den == 0
                coeffs[ell] += num//den
            assert coeffs[-1] == -p//delta
            coeffs[0] -= k**m
            coeffs[-1] += p//delta
            assert all(c % ((p//delta)*u*u) == 0 for c in coeffs)
    return len(primes)


def check_split_cubic_mod_prime_square(psi, complementary, norm_poly, z, lam):
    """Check the entire coordinate cubic factor at a prime square in (H18)."""
    p, q = 11, 43
    modulus = q**2
    a, c = 875, 1153
    assert (pow(a,p,modulus) + 1 + pow(c,p,modulus)) % modulus == 0
    z_value = shape(a, c, modulus)
    lambda_value = -a*c*pow(a+1+c, -3, modulus) % modulus
    assert (z_value,lambda_value) == (1228,1131)
    assert psi_mod(p,z_value,modulus) == 0
    assert int(norm_poly.eval(lambda_value)) % modulus == 0

    t, x = symbols("t x")
    m, nu = (p-1)//2, (p-5)//2
    kappa_poly = sum(coef*t**(m-j) for (j,),coef in psi.eval(lam,0).terms())
    factor = sum(coef*t**(nu-j-ell)*(x-1)**(nu-ell)*(t*(x-1)*x**2+x)**ell
                 for (j,ell),coef in complementary.terms())
    coordinate_poly = Poly(resultant(kappa_poly, factor, t), x)
    assert coordinate_poly.degree() == 3*m*nu
    assert coordinate_poly.LC() == p**nu
    assert abs(coordinate_poly.eval(0)) == coordinate_poly.eval(1) == 1
    cubic = Poly(x**3-x**2+(z_value-lambda_value)*x+lambda_value, x)
    remainder = coordinate_poly.rem(cubic)
    assert all(int(coef) % modulus == 0 for coef in remainder.all_coeffs())
    inv_sum = pow(a+1+c, -1, modulus)
    for coordinate in (a, 1, c):
        normalized = coordinate*inv_sum % modulus
        assert int(coordinate_poly.eval(normalized)) % modulus == 0

def check_integral_candidate():
    p = 5
    u, v, d = 137, 275, 232
    a, b, side = u**p, v**p//p, d**p
    height = (a+b+side)//2
    x, y = height-b, height-a
    assert (x,y,height) == (202909160257, 469200170175, 517461894632)
    assert x+y == side and x % p and y % p == 0 and height % p
    assert gcd(x,y) == gcd(x,height) == gcd(y,height) == 1
    for coordinate, root in zip((x,y,height),(u,v,d)):
        assert coordinate % root == 0 and gcd(root, coordinate//root) == 1
    assert 2*height > (p+1)**p and x+y > height
    assert x**p >= height**(p-1) and 2*x**p <= height**p <= 2*y**p
    product = u*v*d
    w, rem = divmod(x+y-height, product)
    assert rem == 0 and (product,w) == (8740600,17693)
    V = (x//u)*(y//v)*(height//d)
    h, k = product**(p-3)//p, w**3
    norm = k*k - 5*k*h + 5*h*h
    assert h > k and gcd(norm,V) == 1 and V > 1
    assert norm-V == w*(x**p+y**p-height**p)//product**p


def check_global_signs():
    """Check (H19) independently on residues with both markings and both parities."""
    from sympy import jacobi_symbol
    from sympy.ntheory.modular import crt

    models = 0
    for p in (5, 7, 11, 13, 17, 19):
        m = (p-1)//2
        for delta in (1, p):
            u = 2*delta
            seen = 0
            for w in range(3, 24*max(u*u,p)+4, 2):
                if gcd(u,w) != 1 or ((w % p == 0) != (delta == 1)):
                    continue
                if delta == 1:
                    v_base = 3 if m % 2 else 1
                else:
                    v_base = int(crt([4,p*p], [3 if m % 2 else 1,1])[0])
                if (pow(w,3*m,u*u)-(p//delta)*pow(v_base,m-1,u*u)) % (u*u):
                    continue
                # CRT combines the actual leading congruences at U, w and p.
                k0 = u**(p-1)//delta
                v, v_modulus = map(int, crt([u*u,w], [v_base,k0]))
                v += v_modulus
                n_w = (-1)**m*pow(delta,2-m,w)*pow(u,2*m*(m-2),w)
                n, n_modulus = map(int, crt([u*u,w], [pow(v,m-2,u*u),n_w]))
                n += n_modulus
                assert gcd(n,delta*w) == gcd(v,delta*w) == 1
                expected = (-1)**m if delta == 1 else 1
                assert v % p == 1 and n % p == expected % p
                assert int(jacobi_symbol(-delta*w,v)) == 1
                assert int(jacobi_symbol(-delta*w,n)) == expected
                seen += 1
                if seen == 3:
                    break
            assert seen == 3
            models += seen
    return models

def psi_mod(p, z, modulus):
    """Trace of X^p in the free quadratic algebra X^2 = X-z."""
    def multiply(left, right):
        a,b = left
        c,d = right
        return ((a*c+a*d+b*c) % modulus, (b*d-z*a*c) % modulus)
    value, base = (0,1),(1,0)
    while p:
        if p & 1:
            value = multiply(value, base)
        base = multiply(base, base)
        p //= 2
    return (value[0] + 2*value[1]) % modulus


def shape(a, c, modulus):
    return (a+1)*(1+c)*(a+c)*pow(a+1+c, -3, modulus) % modulus


def check_cusp_filtration():
    """Compute dimensions of low-degree forms with vanishing jets at all three cusps."""
    dimensions = {}
    for degree in range(4):
        monomials = [(i,j,degree-i-j) for i in range(degree+1)
                     for j in range(degree-i+1)]
        for order in range(1,5):
            # Tangents have contact p >= 7. Through order 3 the jets are those
            # of (t,1,-1) and its cyclic permutations on these tangent lines.
            rows = []
            for cusp in range(3):
                for jet in range(order):
                    rows.append([(-1)**powers[(cusp+2) % 3] if powers[cusp] == jet else 0
                                 for powers in monomials])
            dimensions[order,degree] = len(monomials)-Matrix(rows).rank()
    for order,expected in ((1,(1,1)), (2,(2,1)), (3,(3,2)), (4,(3,1))):
        least = next(d for d in range(4) if dimensions[order,d])
        assert (least,dimensions[order,least]) == expected
    return {s: tuple(dimensions[s,d] for d in range(4)) for s in range(1,5)}


def check_residual_fibres():
    """Compare the two norm tests with the actual nonzero branch in three finite fields."""
    counts = {}
    for p,q in ((7,41), (7,167), (37,73)):
        simple_shapes = [z for z in range(1,q) if psi_mod(p,z,q) == 0]
        assert len(simple_shapes) == (p-1)//2 and q % p == p-1
        branches = {}
        for z in simple_shapes:
            fibre = set()
            for lam in range(1,q):
                c0,c1,c2 = 3,1,(1-2*(z-lam)) % q
                for _ in range(3,p+1):
                    c0,c1,c2 = c1,c2,(c2-(z-lam)*c1-lam*c0) % q
                if c2 == 0:
                    fibre.add(lam)
            branches[z] = fibre
        # Split cyclotomic norm factors allow different conjugates at this stage.
        norm_roots = set().union(*branches.values())
        coordinate_roots = {x for x in range(2,q) for z in simple_shapes
                            if (x*x+z*x*pow(x-1,-1,q)) % q in branches[z]}
        candidates = scalar = coordinate = actual = ordered = 0
        powers = [pow(x,p,q) for x in range(q)]
        for a in range(2,q):
            for b in range(2,q):
                c = (1-a-b) % q
                z = (1-a)*(1-b)*(1-c) % q
                if c < 2 or z not in branches:
                    continue
                lam = -a*b*c % q
                fermat = (powers[a]+powers[b]+powers[c]) % q == 0
                assert fermat == (lam in branches[z])
                ordered += fermat
                if a < b < c:
                    candidates += 1
                    scalar += lam in norm_roots
                    coordinate += all(x in coordinate_roots for x in (a,b,c))
                    actual += fermat
        counts[p,q] = (candidates, scalar, coordinate, actual, ordered)
    assert counts == {(7,41):(16,1,0,0,0), (7,167):(84,4,2,2,12),
                      (37,73):(202,28,0,0,0)}
    return counts


def check_forbidden_prime_sieve():
    p, q = 2147483929, 4294967857
    assert p % 4 == 1 and q == 2*p-1
    for prime in (p, q):
        assert all(prime % d for d in range(2, isqrt(prime)+1))
    coordinates = (2, 3, -4)
    assert sum(coordinates) == 1 and psi_mod(p, 10, q) == 0
    z = 1
    for a in coordinates:
        z *= 1-a
    assert z == 10
    assert sum(pow(a,p,q) for a in coordinates) % q == 1
    # Discard one potentially singular cubic, its points at infinity and the coordinate zeros.
    smooth_branches = (p-1)//2-1
    points_per_branch = q-8-2*(isqrt(q)+1)
    excluded = (q-1)*smooth_branches*points_per_branch
    assert excluded*100000 > 24999*q**3
    return p,q

def check_external_prime():
    p, q = 2147483867, 21474838669
    assert q == 10*p-1
    assert all(n % t for n in (p,q) for t in range(2,isqrt(n)+1))
    a0,c0 = 11,19432703523
    z = shape(a0,c0,q)
    assert z == 21465747782 and psi_mod(p,z,q) == 0
    assert (pow(a0,p,q)+1+pow(c0,p,q)) % q == 0
    assert gcd(q, a0*c0*(a0+1)*(c0+1)*(a0+c0)*(a0+1+c0)) == 1

    invsum = pow(a0+1+c0, -1, q)
    za = z*(pow(a0+1,-1,q) + pow(a0+c0,-1,q) - 3*invsum) % q
    zc = z*(pow(c0+1,-1,q) + pow(a0+c0,-1,q) - 3*invsum) % q
    ea, ec = p*pow(a0,p-1,q) % q, p*pow(c0,p-1,q) % q
    assert (ea*zc-ec*za) % q == 14550657760
    difference = (psi_mod(p,z+q,q*q)-psi_mod(p,z,q*q)) % (q*q)
    assert difference % q == 0 and difference != 0
    ga, gc = za*(difference//q) % q, zc*(difference//q) % q
    inv_det = pow(ea*gc-ec*ga, -1, q)

    valuations = (1,2,3,5)
    for e in valuations:
        a,c,m = a0,c0,q
        for _ in range(e+1):
            modulus = m*q
            f = (pow(a,p,modulus)+1+pow(c,p,modulus)) % modulus
            g = (psi_mod(p,shape(a,c,modulus),modulus)-q**e) % modulus
            assert f % m == g % m == 0
            da = inv_det*(ec*(g//m)-gc*(f//m)) % q
            dc = inv_det*(ga*(f//m)-ea*(g//m)) % q
            a,c,m = a+m*da,c+m*dc,modulus
        assert (pow(a,p,m)+1+pow(c,p,m)) % m == 0
        assert psi_mod(p,shape(a,c,m),m) == q**e
        inv_p = pow(p,-1,(m//q)*(q-1))
        for gap in (a+1, c+1, a+c):
            for mark in (1,p):
                unit = mark*gap % m
                assert pow(pow(unit,inv_p,m),p,m) == unit
    return valuations


if __name__ == "__main__":
    print("Symbolic derivative, resultant, and coefficient checks at prime exponents:",
          check_polynomial_identities())
    print("Whole coordinate cubic divides the norm polynomial modulo 43 squared at p=11")
    check_integral_candidate()
    print("Complete integral candidate rejected by the norm at p=5")
    print("Global quadratic reciprocity residue models:", check_global_signs())
    print("Explicit forbidden prime and sieve bound above 24.999 percent:", check_forbidden_prime_sieve())
    print("External q-adic valuations checked to two extra digits:", check_external_prime())
    print("Cusp jet kernel dimensions in degrees 0 through 3:", check_cusp_filtration())
    print("External fibre counts (distinct unordered: candidates, scalar norm, coordinate norm,"
          " Fermat; all ordered Fermat):", check_residual_fibres())
