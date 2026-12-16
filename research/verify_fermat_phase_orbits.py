"""Exact checks for the phase orbits, intersections, products and ray depths."""

from math import comb

from flint import fmpq, fmpq_poly, fmpz_mod_poly_ctx, fmpz_poly
from sympy import Poly, QQ, bernoulli, cyclotomic_poly, n_order, primerange, symbols


def phase_lines(p):
    # Record the sign and the two exponents in the third coefficient.
    space = set()
    orbits = set()
    for sign in (-1, 1):
        for r in range(p):
            for t in range(p):
                conjugates = []
                for k in range(1, p):
                    v, w = t*k % p, (t+1)*k % p
                    if sign == 1 and w < v:
                        v, w = w, v
                    conjugates.append((r*k % p, sign, v, w))
                orbit = frozenset(conjugates)
                space.update(orbit)
                orbits.add(orbit)
    full = [orbit for orbit in orbits if len(orbit) == p-1]
    exceptional = [orbit for orbit in orbits if len(orbit) != p-1]
    assert len(full) == (3*p*p-1)//2 and len(exceptional) == 1
    assert all(r == 0 and sign == 1 and (v+w) % p == 0
               for r, sign, v, w in exceptional[0])
    assert len(space) == sum(map(len, orbits))
    return sorted(space)


def poly_power(value, exponent, modulus):
    result = fmpz_poly([1])
    while exponent:
        if exponent % 2:
            result = result*value % modulus
        value = value*value % modulus
        exponent //= 2
    return result


def check_intersections(p, lines):
    phi = fmpz_poly([1]*p)
    X = fmpz_poly([0, 1])
    roots = [X**i % phi for i in range(p)]
    checked = 0
    # The automorphisms of the curve and of K carry a first line of either
    # sign to u=1, v=1+sign*xi and preserve the complete set of second lines.
    for sign in (-1, 1):
        v = 1+sign*X
        for r, other_sign, i, j in lines:
            u1, v1 = roots[r], roots[i]+other_sign*roots[j]
            if r == 0:
                if v == v1:
                    continue
                assert v-v1
            else:
                x, y, z = (v1-u1*v) % phi, v-v1, u1-1
                assert sum(poly_power(v,p,phi) for v in (x,y,z)) % phi
            checked += 1
    assert checked == 2*(len(lines)-1)
    return checked


def valuation(n, p):
    n = abs(int(n))
    assert n
    result = 0
    while n % p == 0:
        result += 1
        n //= p
    return result


def lambda_valuation(poly, p):
    shifted = poly(fmpz_poly([1, -1]))
    return min((p-1)*valuation(coeff,p)+i
               for i, coeff in enumerate(shifted.coeffs()) if coeff)


def check_products(p, h):
    phi = fmpz_poly([1]*p)
    X = fmpz_poly([0, 1])
    roots = [X**i % phi for i in range(p)]
    A = p*h-1
    # The identity and exact wild valuation use only this depth of a+b.
    a, b, c = -1-p**A, 1, p**h
    checked = 0
    for r in range(1, p):
        f = a+roots[r]*b
        jf = a+roots[-r]*b
        fp, jfp = poly_power(f,p,phi), poly_power(jf,p,phi)
        for sign in (-1, 1):
            C, jC = 1+sign*X, 1+sign*roots[-1]
            yp = fp+poly_power(C*c,p,phi)
            jyp = jfp+poly_power(jC*c,p,phi)
            product = fmpz_poly([1])
            for z in roots:
                product = (product*(f+z*C*c)) % phi
            assert product == yp
            difference = (yp*jfp-jyp*fp) % phi
            denom = (jyp*fp) % phi
            depth = lambda_valuation(difference,p)-lambda_valuation(denom,p)
            assert depth == (2*p*(p-1)*h-1 if sign==-1 else p*((p-1)*h-1))
            checked += 1
    return checked


def check_local_prime(p, ell, phase, a, b, c):
    # Complete factorization of both binary forms at a local Fermat point.
    assert pow(phase,p,ell) == 1 and phase != 1
    assert (a**p+b**p+c**p) % ell == 0
    root = [pow(phase,k,ell) for k in range(p)]
    hits = []
    for sign in (-1, 1):
        ks = range(1,p) if sign==-1 else range(1,(p+1)//2)
        for k in ks:
            C = 1+sign*root[k]
            for s in range(p):
                term = (pow(root[s]*b+C*c,p,ell) - pow(b,p,ell) - pow(c,p,ell)) % ell
                product = 1
                for j in range(p):
                    value = (root[j]*a+root[s]*b+C*c) % ell
                    if not value:
                        hits.append((sign,k,s,j))
                    product = product*value % ell
                assert term == product
                if sign == 1:
                    swapped = (root[(s-k)%p]*b+(1+root[p-k])*c) % ell
                    assert pow(swapped,p,ell) == pow(root[s]*b+C*c,p,ell)
    assert hits
    return hits


def check_shifted_coefficients(p):
    R = fmpz_mod_poly_ctx(p)
    X = R.gen()
    modulus = X**(p-1)
    roots = [pow(1-X,i,modulus) for i in range(p)]
    one = R.one()
    inv = roots[-1]
    for m in range(2,p-3):
        weights = [-pow(i,-m,p) % p for i in range(1,p)]
        first, second = [], []
        for shift in range(p):
            terms = [one-roots[(i+shift)%p] for i in range(1,p)]
            first.append(sum(b*w for b,w in zip(weights,terms)) % modulus)
            second.append(sum(b*w*w for b,w in zip(weights,terms)) % modulus)
        shifts = range(p) if p<=11 else (0,1,2,p//2,p-1)
        for i in shifts:
            for j in shifts:
                linear = inv*first[i]-first[j]
                quad = (one+inv)*linear + 4*first[j] - inv**2*second[i]-second[j]
                assert int(linear[m]) == 0
                assert int(quad[m]) == 2*pow(2,m,p)*int(first[0][m]) % p
                assert bool(int((inv**2*second[i]+second[j])[m])) == (pow(2,m-1,p)!=1)


def check_three_way_collision(hits):
    p,ell,base,y = 37,673549,339583,195927
    modulus = ell**4
    root = pow(base,ell**3,modulus)
    phase = [pow(root,i,modulus) for i in range(p)]
    def coefficients(hit):
        sign,k,s,j = hit
        scalar = phase[-j]
        return scalar*phase[s] % modulus, scalar*(1+sign*phase[k]) % modulus
    assert len(hits) == 3
    for selected in hits:
        u,v = coefficients(selected)
        results = []
        for depth in (2,3):
            b = 1+y
            def residual(B):
                A = ell**depth-u*B-v
                return (pow(A,p,modulus)+pow(B,p,modulus)+1) % modulus
            assert residual(b)%ell == 0
            derivative = (residual(b+ell)-residual(b))//ell % ell
            for _ in range(3):
                b = (b-pow(derivative,-1,ell)*residual(b)) % modulus
            assert residual(b) == 0
            a = (ell**depth-u*b-v) % modulus
            values = []
            for hit in hits:
                U,V = coefficients(hit)
                values.append(valuation((a+U*b+V) % modulus,ell))
            assert values == [depth if hit==selected else 1 for hit in hits]
            results.append(values)
        print("selected", selected, "depths", results)


def check_coordinate_intersection(p):
    phi = fmpz_poly([1]*p)
    X = fmpz_poly([0,1])
    candidates = set()
    survivors = set()
    count = 0
    for k in range(1,p):
        if k>pow(k,-1,p):
            continue
        n = abs(phi.resultant(1-X-X**k))
        product = 1
        for prime, multiplicity in n.factor():
            assert prime.is_prime() and multiplicity>0
            product *= prime**multiplicity
            ell = int(prime)
            if ell == p:
                continue
            degree = int(n_order(ell%p,p))
            if pow(ell,degree,p*p) != 1:
                continue
            candidates.add((ell,degree))
            if pow(p,(ell**degree-1)//p,ell) == 1:
                survivors.add((ell,degree))
        assert product == n
        count += 1
    assert count == (p+1)//2
    return sorted(candidates), sorted(survivors)


def check_binary_polynomials(p):
    phi = fmpz_poly([1]*p)
    z = fmpz_poly([0,1])
    roots = [z**i % phi for i in range(p)]
    U = fmpq_poly([0,1])
    polynomials, constants = {}, {}
    for sign in (-1,1):
        indices = range(1,p) if sign==-1 else range(1,(p+1)//2)
        shifts = [1+sign*roots[k] for k in indices]
        M = fmpz_poly([1])
        for C in shifts:
            M = M*(poly_power(C,p,phi)-1) % phi
        assert M.degree() == 0
        constants[sign] = int(M[0])
        degree = (p-1)*len(shifts)
        # Each scalar is an exact value of the norm at X=x, Y=1.
        nodes = [x**p for x in range(degree+1)]
        differences = []
        for x, node in enumerate(nodes):
            value = fmpz_poly([1])
            for C in shifts:
                for root in roots:
                    factor = poly_power(x*root+C,p,phi)-node-1
                    value = value*factor % phi
            assert value.degree() <= 0
            differences.append(fmpq(value[0]))
        poly, basis = fmpq_poly([]), fmpq_poly([1])
        for k, node in enumerate(nodes):
            poly += differences[0]*basis
            basis *= U-node
            differences = [(right-left)/(nodes[k+i+1]-nodes[i])
                           for i,(left,right) in enumerate(zip(differences,differences[1:]))]
        assert poly.degree()==degree and all(c.denominator==1 for c in poly.coeffs())
        assert poly(-1-U)==poly and poly[0]==constants[sign]**p
        polynomials[sign] = poly
    gm, gp = polynomials[-1], polynomials[1]
    assert constants[-1] == (2**p-1)*constants[1]**2
    assert (gm-(2**p-1)**p*gp**2) % (U*(1+U)) == 0
    assert (gm-p**p*gp**2).degree()<gm.degree()
    check_model_norm(p,gm)
    def at_c(poly,c):
        return sum(int(k)*c**(p*(poly.degree()-i)) for i,k in enumerate(poly.coeffs()))
    c = p**3
    a,b = at_c(gm,c), at_c(gp,c)
    assert valuation(a,p)==p*p and valuation(b,p)==p*(p-1)//2
    assert (a//p**(p*p)-(b//p**(p*(p-1)//2))**2)%c == 0


def check_model_norm(p, gm):
    x,t = symbols("x t")
    phi = Poly(cyclotomic_poly(p,x),x)
    field = QQ.alg_field_from_poly(phi,alias="z")
    ring = field.poly_ring(t)
    T, z = ring.gens[0], ring(field.unit)
    model = T**(p-1) + sum(comb(p,j)*(1-z**j)*T**(p-1-j) for j in range(1,p))
    def abs_field_norm(value):
        return phi.resultant(Poly.from_list(value.to_list(),x))
    # Check every coefficient via degree+1 distinct norm evaluations.
    for u in range(gm.degree()+1):
        value = model.resultant(u*T**p-(T+1)**p)
        assert abs_field_norm(value)==int(gm(u))
    gamma = model.resultant(1+2*T)
    assert gamma == (-(1-2*z)**p)[(0,)]
    assert model.resultant(T)**(p-1) == ((-p*(1-z**(p-1)))**(p-1))[(0,)]


if __name__ == "__main__":
    for p in (5,7):
        check_binary_polynomials(p)
    for p in (5, 7, 11, 17, 37):
        lines = phase_lines(p)
        checks = check_intersections(p,lines) if p<=17 else None
        ray_checks = sum(check_products(p,h) for h in (3,4))
        check_shifted_coefficients(p)
        print(p, "lines",len(lines),"intersection pairs",checks,"ray checks",ray_checks)
    for p,ell,phase,y in ((5,131,53,62), (37,673549,339583,195927)):
        hits = check_local_prime(p,ell,phase,-1-phase*y,1+y,1)
        print(p,ell,"binary factors vanishing",hits)
        if p==37:
            check_three_way_collision(hits)
    irregular = [p for p in primerange(5,264)
                 if any(bernoulli(k).p % p==0 for k in range(2,p-2,2))]
    expected_counts = {37:1,59:0,67:1,101:0,103:0,131:0,149:0,157:1,233:3,257:2,263:0}
    assert set(irregular) == set(expected_counts)
    for p in irregular:
        candidates, survivors = check_coordinate_intersection(p)
        assert len(candidates)==expected_counts[p] and not survivors
        print("coordinate intersection",p,candidates,survivors,flush=True)
