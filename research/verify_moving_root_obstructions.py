"""Exact checks on complete linear roots and simultaneous marked external branches."""

from fractions import Fraction
from itertools import permutations, product
from math import comb, gcd, lcm, prod

from sympy import Matrix, Poly, Rational, cyclotomic_poly, divisors, factorint, integer_nthroot, isprime, primitive_root, series, symbols
from sympy.matrices.normalforms import hermite_normal_form
from sympy.ntheory import n_order
from sympy.ntheory.modular import crt


def valuation(n, q):
    assert n != 0
    exponent = 0
    while n % q == 0:
        n //= q
        exponent += 1
    return exponent


def recover(p, roots, marks):
    if any(r**p % mark for r, mark in zip(roots, marks)):
        return None
    a, b, s = [r**p // mark for r, mark in zip(roots, marks)]
    if (s+a+b) % 2:
        return None
    height = (s+a+b)//2
    return (height-b, height-a, height), (s-b, s-a, a+b)


def exact_on_support(n, cross):
    # The factor 2 in twice the recovered coordinate costs one extra 2-adic digit.
    return all(cross != 0 and valuation(cross, q) == e + (q == 2)
               for q, e in factorint(n).items())


def check_complete_roots():
    p = 5
    checks = 0
    hit = set()
    for roots in product(range(1, 13), repeat=3):
        u, v, d = roots
        if gcd(u,v)*gcd(v,d)*gcd(d,u) != 1:
            continue
        for marks in ((1,1,1),(p,1,1),(1,p,1),(1,1,p)):
            recovered = recover(p, roots, marks)
            if recovered is None:
                continue
            coords, crosses = recovered
            for n, value, cross in zip(roots, coords, crosses):
                direct = value % n == 0 and gcd(value//n, n) == 1
                assert direct == exact_on_support(n, cross)
                checks += 1
                if direct and n > 1:
                    hit.update(factorint(n))
    assert {2, 3}.issubset(hit)

    # A primitive integral example with all three roots carrying the full multiplicities.
    roots, marks = (137,275,232), (1,5,1)
    coords, crosses = recover(5, roots, marks)
    x, y, h = coords
    assert coords == (202909160257,469200170175,517461894632)
    assert gcd(x,y) == gcd(x,h) == gcd(y,h) == 1 and 2*x < h
    assert all(exact_on_support(n,cross) for n,cross in zip(roots,crosses))
    assert valuation(roots[1],p) == valuation(crosses[1],p) == 2
    u, v, d = roots
    a, b, s = u**5, v**5//5, d**5
    # With u and v fixed the opposite power lies in one CRT class modulo uv.
    residue, modulus = crt([u,v], [b,a])
    assert s % int(modulus) == int(residue)
    assert (a+b) % d == 0 and (a+b) % (2*d) == 0
    gap = d-v
    assert (marks[0]*gap**p-marks[2]*u**p) % v == 0
    assert (marks[0]*gap**p-marks[1]*u**p) % d == 0
    assert pow(x,5) + pow(y,5) != pow(h,5)
    return checks


def check_real_cusp():
    # Normalize by H^(1/p) and remove the three marks. The positive real
    # parameter t=x/H then gives y/H=(1-t^p)^(1/p) exactly.
    t = symbols("t", positive=True)
    for p in (5,7,11,13):
        alpha = Rational(1,p)
        y = (1-t**p)**alpha
        gap = series((y+t)**alpha-(1-t)**alpha,t,0,5).removeO()
        assert gap == 2*t/p + Rational((p-1)*(2*p-1),3*p**3)*t**3
        # p^(1/p) times the smallest unmarked root divided by H^(1/p).
        small = series((p*(1-y))**alpha,t,0,p+2).removeO()
        assert small == t + Rational(p-1,2*p**2)*t**(p+1)
        # For X=u/v put t=X*T0/b so that the positive centre is (F,G)=(1,1)
        # in F=T/T0, G=Y/Y0. Terms involving X^p do not affect this precision.
        f = 1+(1-alpha)*t+(1-alpha)*(2-3*alpha)*t**2/2
        assert series(f**p-(1+t*f)**(p-1),t,0,3).removeO() == 0
        g = 1+2*alpha*t+alpha*(1-alpha)*(2-alpha)*t**3/3
        assert series(g**p-1-2*t*f,t,0,4).removeO() == 0


def check_first_unit():
    t = symbols("t")
    counts = []
    for p in (7, 11, 13, 17, 19, 23, 29, 31, 37):
        order = p-3
        factors = Poly(cyclotomic_poly(order, t), t, modulus=p).factor_list()[1]
        modulus = factors[0][0].monic()
        deg = modulus.degree()
        powers = [Poly(1,t,modulus=p)]
        generator = Poly(t,t,modulus=p)
        for _ in range(1,order):
            powers.append((powers[-1]*generator).rem(modulus))
        assert (powers[-1]*generator).rem(modulus) == powers[0]
        assert len({g.as_expr() for g in powers}) == order
        vectors = set()
        for exponent in range(order):
            eta = powers[exponent]
            xi = powers[(2*exponent) % order]
            if xi == powers[0]:
                continue
            # The first correction y=eta+t_j/(2xi) solves the scaled cubic
            # y^3-t_j*y^2+(J-1)y-t_j*J to order two when J=1-xi+O(t_j^2).
            correction = pow(2,-1,p)*powers[(-2*exponent) % order]
            assert (2*xi*correction-xi-(1-xi)).rem(modulus).is_zero
            unit_digit = (-(2*xi-1)*powers[(-3*exponent) % order]).rem(modulus)
            # Direct expansion, after dividing (1-r+)/(1-r-) by its residue -1.
            assert (unit_digit*eta+2*(1-correction)).rem(modulus).is_zero
            vector = [int(unit_digit.nth(i)) % p for i in range(deg)]
            first = next(v for v in vector if v)
            vectors.add(tuple(v*pow(first,-1,p) % p for v in vector))
        assert 0 < len(vectors) <= (p-5)//2 < p
        # Produce an actual linear functional nonzero on all first-unit lines.
        coeffs = []
        for i in range(deg):
            forbidden = set()
            for v in vectors:
                if v[i] and not any(v[i+1:]):
                    value = sum(a*b for a,b in zip(coeffs,v))
                    forbidden.add(-value*pow(v[i],-1,p) % p)
            coeffs.append(next(k for k in range(p) if k not in forbidden))
        assert all(sum(a*b for a,b in zip(coeffs,v)) % p for v in vectors)
        counts.append((p,deg,len(vectors)))
    return counts


def check_second_unit_newton():
    """Recompute the first kappa coefficient of the normalized real unit from C_p."""
    x = symbols("x")
    verified = []
    for p in (37,41,43):
        m = (p-1)//2
        nu = m-2
        # Power sums for X^3-X^2+(z-lambda)X+lambda, in Z[z,lambda].
        n0 = {(0,0):3}
        n1 = {(0,0):1}
        n2 = {(0,0):1, (1,0):-2, (0,1):2}
        for _ in range(3,p+1):
            value = dict(n2)
            for (a,b), coefficient in n1.items():
                value[a+1,b] = value.get((a+1,b),0) - coefficient
                value[a,b+1] = value.get((a,b+1),0) + coefficient
            for (a,b), coefficient in n0.items():
                value[a,b+1] = value.get((a,b+1),0) - coefficient
            n0, n1, n2 = n1, n2, {key:v for key,v in value.items() if v}

        # Q0(J)+k Q1(J) = k^nu C_p(1/k,J/k) mod k^2.
        layers = [0,0]
        for (a,b), coefficient in n2.items():
            if not b:
                continue
            assert a >= 1 and coefficient % p == 0
            depth = nu - (a+b-2)
            assert depth >= 0
            if depth < 2:
                layers[depth] -= coefficient//p * x**(b-1)
        q0, q1 = (Poly(layer,x,modulus=p) for layer in layers)
        modulus = Poly(sum(x**i for i in range(m-1)),x,modulus=p)
        j0 = Poly(1-x,x,modulus=p)
        assert q0.compose(j0).rem(modulus).is_zero
        j1 = (-q1.compose(j0) * q0.diff().compose(j0).invert(modulus)).rem(modulus)
        s0 = Poly(x,x,modulus=p).invert(modulus)
        # The cubic in s=1-r is 1-(1-J)s-k*s*(1-s)^2.
        relative_s1 = (s0 * (j1-(1-s0)**2)).rem(modulus)
        sigma = (p*p-1)//24
        relative_unit1 = (-2*sigma-3*relative_s1).rem(modulus)
        target = Poly(12*x*x-12*x+1,x,modulus=p)
        assert (Poly(12*x**3,x,modulus=p)*relative_unit1-target).rem(modulus).is_zero
        assert relative_unit1.gcd(modulus).degree() == 0
        verified.append((p,modulus.degree()))
    return verified


def check_marked_fibre():
    p, q, zeta = 7, 6287, 2397
    assert isprime(q) and q % p == 1 and pow(zeta,p,q) == 1 and zeta != 1
    coordinates = []
    for j in range(1,(p+1)//2):
        kappa = (2-pow(zeta,j,q)-pow(zeta,-j,q)) % q
        z = pow(kappa,-1,q)
        assert (1-7*z+14*z*z-7*z**3) % q == 0
        lam = (2*z-1) % q
        roots = tuple(r for r in range(q) if (r**3-r*r+(z-lam)*r+lam) % q == 0)
        assert len(roots) == 3 and all(r not in (0,1) for r in roots)
        assert sum(pow(r,p,q) for r in roots) % q == 0
        phases = [pow(1-r,(q-1)//p,q) for r in roots]
        for marks in ((1,1,1),(7,1,1),(1,7,1),(1,1,7)):
            # A common projective scaling exists exactly when the three phases agree.
            marked = [v*pow(c,(q-1)//p,q) % q for c,v in zip(marks,phases)]
            assert len(set(marked)) > 1
            delta = max(marks)
            beta = [kappa*pow(c*(1-r),3,q)*pow(delta,-1,q) % q
                    for r,c in zip(roots,marks)]
            assert beta[0]*beta[1]*beta[2] % q == 1
            assert any(pow(b,(q-1)//p,q) != 1 for b in beta)
        coordinates.append(roots)
    assert coordinates == [(1312,1703,3273),(3619,3970,4986),(2241,5032,5302)]
    return 6*len(coordinates)


def check_marked_root_fibres():
    """Count (H35) with t1+t2+t3=2, product z and both marked power ratios."""
    p, q = 7, 6287
    inv_two = pow(2,-1,q)
    square_roots = {r*r % q:r for r in range((q+1)//2)}
    power_counts = [0]*q
    for r in range(1,q):
        power_counts[pow(r,p,q)] += 1
    assert set(power_counts) == {0,p}
    inverses = [0]+[pow(r,-1,q) for r in range(1,q)]
    markings = ((1,1,1),(p,1,1),(1,p,1),(1,1,p))
    counts = []
    for z in (45,1065,5179):
        total = allowed = 0
        base_counts = [0]*4
        lift_counts = [0]*4
        for t1 in range(1,q):
            pair_sum = (2-t1) % q
            pair_product = z*inverses[t1] % q
            disc = (pair_sum**2-4*pair_product) % q
            if disc not in square_roots:
                continue
            root = square_roots[disc]
            for signed_root in ((root,-root) if root else (0,)):
                t2 = (pair_sum+signed_root)*inv_two % q
                t3 = (pair_sum-t2) % q
                assert t1*t2*t3 % q == z
                total += 1
                if 1 in (t1,t2,t3):
                    continue
                allowed += 1
                for i,(d1,d2,d3) in enumerate(markings):
                    inv_last = inverses[d3*t3 % q]
                    roots1 = power_counts[d1*t1*inv_last % q]
                    roots2 = power_counts[d2*t2*inv_last % q]
                    if roots1 and roots2:
                        base_counts[i] += 1
                        lift_counts[i] += roots1*roots2
        assert total-allowed == 6
        assert lift_counts == [49*c for c in base_counts]
        counts.append((total,allowed,base_counts,lift_counts))
    assert [row[:3] for row in counts] == [
        (6159,6153,[102,120,120,120]),
        (6237,6231,[111,140,140,140]),
        (6219,6213,[114,146,146,146]),
    ]
    return counts


def check_root_slopes_mod_prime_square():
    """Evaluate the two-root resultant on the particular common branch in (H36)."""
    p, q = 11, 43
    modulus = q**2
    coords = (875,1,1153)
    total = sum(coords)
    normalized = tuple(a*pow(total,-1,modulus) % modulus for a in coords)
    assert normalized == (878,113,859)
    a,b,c = normalized
    z = (1-a)*(1-b)*(1-c) % modulus
    lam = -a*b*c % modulus
    assert (z,lam) == (1228,1131)
    x = symbols("x")
    cubic = Poly(x**3-x**2+(z-lam)*x+lam,x)
    factors = Poly((x-a)*(x-b)*(x-c),x)
    assert all(int(k) % modulus == 0 for k in (cubic-factors).all_coeffs())
    assert len({r % q for r in normalized}) == 3
    # In this residue ring p*z*lam is a unit, so C=(psi-A)/(p*z*lam) is defined.
    prev, psi = 2,1
    for _ in range(2,p+1):
        prev, psi = psi, (psi-z*prev) % modulus
    power_sum = sum(pow(r,p,modulus) for r in normalized) % modulus
    complementary = ((psi-power_sum)*pow(p*z*lam,-1,modulus)) % modulus
    assert psi == power_sum == complementary == 0

    inverse_power = pow(p,-1,q*(q-1))
    slopes = []
    for marks in ((1,1,1),(p,1,1),(1,p,1),(1,1,p)):
        source = [mark*(total-r) % modulus for r,mark in zip(coords,marks)]
        roots = [pow(s,inverse_power,modulus) for s in source]
        assert [pow(t,p,modulus) for t in roots] == source
        marked_units = [mark*(1-r) % modulus for r,mark in zip(normalized,marks)]
        for i in range(3):
            j,k = [j for j in range(3) if j != i]
            inv = pow(roots[i],-1,modulus)
            u,v = roots[j]*inv % modulus, roots[k]*inv % modulus
            slope = (u+v) % modulus
            ratios = [marked_units[h]*pow(marked_units[i],-1,modulus) % modulus
                      for h in (j,k)]
            assert ratios == [pow(u,p,modulus),pow(v,p,modulus)]
            left = Poly(x**p-ratios[0],x)
            right = Poly((slope-x)**p-ratios[1],x)
            assert int(left.eval(u)) % modulus == int(right.eval(u)) % modulus == 0
            assert int(left.resultant(right)) % modulus == 0
            slopes.append(slope)
    return slopes


def check_negative_oriented_weights():
    """Test odd-character projections at the two orientations of the H18 lift."""
    p, q = 11, 43
    coords = (875, 1, 1153)
    marks = ((1,1,1), (p,1,1), (1,p,1), (1,1,p))
    weights = (2, 4, 6, 8)
    pairs = ((1,2), (0,2), (0,1))
    phases_mod_q = ((1,10,1), (1,10,8), (0,10,6), (6,3,6))
    old_roots = []
    for modulus in (q, q*q):
        source = lambda marking: tuple(d*(sum(coords)-a) % modulus
                                       for d,a in zip(marking, coords))
        root_exponent = pow(p, -1, (q-1)*(modulus//q))
        old_roots = [tuple(pow(value,root_exponent,modulus) for value in source(marking))
                     for marking in marks]
        for marking, roots in zip(marks, old_roots):
            assert tuple(pow(r,p,modulus) for r in roots) == source(marking)
        total = sum(coords)
        z = 1
        for a in coords:
            z = z*(total-a)*pow(total,-1,modulus) % modulus
        assert z == 1228 % modulus
        assert sum(pow(a,p,modulus) for a in coords) % modulus == 0

        # Z is the selected root of Z^2 - trace*Z + 1 in the unramified quadratic ring.
        trace = (2-pow(z,-1,modulus)) % modulus
        assert pow(trace*trace-4, (q-1)//2, q) == q-1
        one, zeta = (1,0), (0,1)

        def multiply(x, y):
            a,b = x
            c,d = y
            return ((a*c-b*d) % modulus, (a*d+b*c+trace*b*d) % modulus)

        def power(x, exponent):
            result = one
            while exponent:
                if exponent % 2:
                    result = multiply(result, x)
                x = multiply(x, x)
                exponent //= 2
            return result

        def conjugate(x):
            return ((x[0]+trace*x[1]) % modulus, -x[1] % modulus)

        assert power(zeta, p) == one and zeta != one
        cutoff = (q+1)*(modulus//q)//p  # p-th power criterion in the norm-one group
        for orientation in (1, -1):
            primitive = zeta if orientation == 1 else conjugate(zeta)
            for weight, expected in zip(weights, phases_mod_q):
                for (j,k), residue_phase in zip(pairs, expected):
                    weighted = one
                    for c in range(1,(p+1)//2):
                        a,b = power(primitive,c)
                        factor = ((coords[j]+a*coords[k]) % modulus,
                                  b*coords[k] % modulus)
                        norm, imaginary = multiply(factor, conjugate(factor))
                        assert imaginary == 0 and norm % q
                        # factor/conjugate(factor) = factor^2/norm(factor).
                        rho = tuple(v*pow(norm,-1,modulus) % modulus
                                    for v in multiply(factor,factor))
                        weighted = multiply(weighted, power(rho,pow(c,weight-1,p)))
                    assert multiply(weighted,conjugate(weighted)) == one
                    # At q^2 the cutoff is q times its residue value.
                    phase = orientation*(modulus//q)*residue_phase % p
                    assert power(weighted,cutoff) == power(zeta,phase)
                    if phase == 0:
                        root = power(weighted,pow(p,-1,cutoff))
                        assert power(root,p) == weighted
                        if modulus == q*q and orientation == 1:
                            assert root == (560,688)
    assert old_roots == [(1296,209,385), (1758,209,385),
                         (1296,994,385), (1296,209,274)]
    return phases_mod_q, old_roots


def check_positive_oriented_weights():
    """Exhaust the nonzero p=7, q=1429 external fibre and all projective markings."""
    p, q, generator = 7, 1429, 792
    assert isprime(q) and generator != 1 and pow(generator,p,q) == 1
    pairs = ((1,2), (0,2), (0,1))
    markings = ((1,1,1), (p,1,1), (1,p,1), (1,1,p))
    cutoff = (q-1)//p
    survivors = []
    for t in range(1,(p+1)//2):
        zeta = pow(generator,t,q)
        z = pow(2-zeta-pow(zeta,-1,q),-1,q)
        # At p=7 the complementary polynomial is lambda - 2z + 1.
        lam = (2*z-1) % q
        assert lam and (1-7*z+14*z*z-7*z**3) % q == 0
        roots = tuple(r for r in range(q) if (r**3-r*r+(z-lam)*r+lam) % q == 0)
        assert all((3*r*r-2*r+z-lam) % q for r in roots)
        if len(roots) != 3:
            continue
        assert all(r not in (0,1) for r in roots)
        assert sum(pow(r,p,q) for r in roots) % q == 0
        for marking in markings:
            units = [d*(1-r) % q for d,r in zip(marking,roots)]
            if len({pow(v,cutoff,q) for v in units}) != 1:
                continue
            # Scaling every coordinate by 1/units[0] realizes all three old tests.
            scale = pow(units[0],-1,q)
            old_roots = tuple(next(x for x in range(1,q) if pow(x,p,q) == scale*v % q)
                              for v in units)
            phases = []
            for j,k in pairs:
                weighted = 1
                for c in range(1,(p+1)//2):
                    numerator = roots[j]+pow(zeta,c,q)*roots[k]
                    denominator = roots[j]+pow(zeta,-c,q)*roots[k]
                    assert (numerator*denominator) % q
                    rho = numerator*pow(denominator,-1,q) % q
                    weighted = weighted*pow(rho,c,q) % q  # weight k=2
                symbol = pow(weighted,cutoff,q)
                phases.append(next(i for i in range(p) if pow(zeta,i,q) == symbol))
            survivors.append((t,roots,marking,scale,old_roots,tuple(phases)))
    assert survivors == [(3,(413,1030,1416),(7,1,1),1374,(1,159,52),(4,3,4))]
    return survivors


def check_cofactor_weight_residues():
    """Compare the normalized cusp value with its even-weight expansion (H43a)."""
    checks = 0
    for p, q in ((7, 29), (11, 23), (37, 149), (41, 83), (67, 269)):
        assert isprime(q) and (q - 1) % p == 0
        m = (p - 1) // 2
        cutoff = (q - 1) // p
        zeta = pow(int(primitive_root(q)), cutoff, q)
        factors = {d: (1 - pow(zeta, d, q)) % q for d in range(1, p)}
        even_weights = {}
        for ell in range(2, p - 2, 2):
            direct = -p
            for c in range(1, m + 1):
                exponent = pow(c, ell - 1, p)
                direct = direct * pow(factors[1 + c], exponent, q) % q
                if c > 1:
                    direct = direct * pow(factors[(1 - c) % p], -exponent, q) % q
            triangular = 1
            for b, value in even_weights.items():
                triangular = triangular * pow(value, -comb(ell - 1, b), q) % q
            assert pow(direct, cutoff, q) == pow(triangular, cutoff, q)
            even_weights[ell] = 1
            for d, value in factors.items():
                even_weights[ell] = even_weights[ell] * pow(value, pow(d, ell, p), q) % q
            checks += 1
    return checks


def normalized_root_product(p, root, t, z, modulus):
    """Evaluate (5a) with its Gauss-sum normalization."""
    gauss = sum(pow(root, i * (i + 1) // 2, modulus) for i in range(p))
    total, tail = 0, 1
    for i in reversed(range(p)):
        total = (total + pow(z, i, modulus) * tail) % modulus
        tail = tail * (t + pow(root, -i, modulus)) % modulus
    return total * pow(gauss * pow(z, (p - 1) // 2, modulus), -1, modulus) % modulus


def check_normalized_cofactor_phase():
    """Use the polynomial (5a) at both cusp labels, to the original multiplicity."""
    p, q = 7, 197
    modulus = q**3
    t = q**2
    generator = int(primitive_root(modulus))
    zeta = pow(generator, (q - 1) * q**2 // p, modulus)

    for label in (1, -1):
        z = pow(zeta, label, modulus)
        assert (pow(z, p, modulus) - 1 - pow(t, p, modulus)) % modulus == 0
        value = normalized_root_product(p, zeta, t, z, modulus)
        conjugate = normalized_root_product(p, pow(zeta, -1, modulus), t, z, modulus)
        ratio = value * pow(conjugate, -1, modulus) % modulus
        assert value % (q**2) == pow(zeta, -pow(2, -1, p), q**2)
        assert ratio % (q**2) == pow(zeta, -1, q**2)
        assert pow(ratio, (q - 1) // p, q) == 1
        assert pow(ratio, (q - 1) // (p**2), q) == 191
    return p, q, 191


def check_oriented_divisor_and_cyclic_product():
    """Check sign, full multiplicities, the two prime signs and the cyclic product."""
    from math import prod
    from sympy import cancel, expand

    p, q, root = 7, 6287, 2397
    for coords in ordered_branches_mod_6287():
        quotients = []
        for i, a in enumerate(coords):
            t = a * pow(coords[(i+1)%3], -1, q) % q
            z = -coords[(i+2)%3] * pow(coords[(i+1)%3], -1, q) % q
            value = normalized_root_product(p, root, t, z, q)
            conjugate = normalized_root_product(p, pow(root, -1, q), t, z, q)
            quotients.append(value * pow(conjugate, -1, q) % q)
        assert prod(quotients) % q == pow(root, (p+1)//2, q)
        assert any(pow(v, (q-1)//p, q) != 1 for v in quotients)

    x, y, u, v, w = symbols("x y u v w")
    def mobius(label, point):
        return (label-point)/(1-label*point)
    assert cancel(mobius(mobius(x,y), mobius(x,u)) + mobius(y,u)) == 0
    coords = (u,v,w)
    total = sum(coords)
    gaps = [total-a for a in coords]
    numerator = prod(a+x*gap for a,gap in zip(coords,gaps))
    denominator = prod(gap+x*a for a,gap in zip(coords,gaps))
    assert expand(numerator-x*denominator-(1+x)*(1-x)**3*prod(coords)) == 0
    assert expand(x*numerator-denominator-(x*x-1)*(x*total**3+(x-1)**2*prod(gaps))) == 0

    def lift_simple_root(polynomial, derivative, residue, prime, precision):
        modulus = prime
        for _ in range(1,precision):
            modulus *= prime
            residue = (residue-polynomial(residue)*pow(derivative(residue),-1,modulus)) % modulus
        assert polynomial(residue) % modulus == 0
        return residue

    cases = []
    for w_value, prime, a in ((5,47881,1), (5,13,1), (15,13,2)):
        k, h = w_value**3, 16
        norm = k**3-7*h*k**2+14*k*h**2-7*h**3
        assert valuation(norm,prime) == a
        precision = 2*a+1
        kappa = lift_simple_root(lambda x:x**3-7*x*x+14*x-7, lambda x:3*x*x-14*x+14,
                                 k*pow(h,-1,prime)%prime, prime, precision)
        f = k-kappa*h
        trace = k*kappa-2*k-2*h*kappa
        assert trace % prime and valuation(f,prime) == a
        zero_root = lift_simple_root(lambda x:x*x-trace*x+f*f, lambda x:2*x-trace,
                                     0, prime, precision)
        assert valuation(zero_root,prime) == 2*a and (trace-zero_root)%prime
        cases.append((prime, a))
    # (H56): compare the actual residue degrees with the independent power-limit
    # formula for log(q)/p, including primes that are inert in higher layers.
    for prime, residue_size in ((5,101), (7,197), (7,13**2)):
        t = valuation(residue_size-1,prime)
        for level in range(2,7):
            modulus = prime**level
            degree = prime**max(0,level-t)
            count = prime**(min(t,level)-1)
            exponent = count*((pow(residue_size,degree,modulus**2)-1)//modulus)
            limit_power = prime**(level+1)
            denominator = prime*limit_power
            log_digit = (pow(residue_size,limit_power,modulus*denominator)-1)//denominator
            assert (exponent-log_digit)%modulus == 0
    return cases


def extension_root_monomials(p, q):
    g = int(primitive_root(q))
    logs = {pow(g,a,q):a for a in range(q-1)}
    assert len(logs) == q-1
    zeta = pow(g,(q-1)//p,q)

    def root_monomials(value):
        # W^7=g, and g is not a seventh power: 1,W,...,W^6 form a basis.
        quotient, index = divmod(logs[value],p)
        return [(index,pow(g,quotient,q)*pow(zeta,k,q) % q) for k in range(p)]

    return g, zeta, root_monomials


def ordered_branches_mod_6287():
    q = 6287
    triples = []
    for z in (45,1065,5179):
        lam = (2*z-1) % q
        roots = [r for r in range(q) if (r**3-r*r+(z-lam)*r+lam) % q == 0]
        assert len(roots) == 3
        triples.extend(permutations(roots))
    assert len(set(triples)) == 18
    return triples


def count_geometric_slopes():
    """Enumerate (H36) over F_q[W]/(W^7-g), q=6287, g a primitive root."""
    p, q = 7, 6287
    _, _, root_monomials = extension_root_monomials(p, q)

    def root_sums(a, b):
        sums = set()
        for (i,u),(j,v) in product(root_monomials(a),root_monomials(b)):
            coords = [0]*p
            coords[i] = u
            coords[j] = (coords[j]+v) % q
            sums.add(tuple(coords))
        return sums

    triples = ordered_branches_mod_6287()
    rows = []
    for marks in ((1,1,1),(p,1,1),(1,p,1),(1,1,p)):
        current = []
        for i in range(3):
            j,k = [j for j in range(3) if j != i]
            slopes = set()
            for roots in triples:
                units = [mark*(1-r) % q for r,mark in zip(roots,marks)]
                inv = pow(units[i],-1,q)
                slopes.update(root_sums(units[j]*inv % q,units[k]*inv % q))
            rational = sum(not any(slope[1:]) for slope in slopes)
            special = None
            if marks[j] == marks[k] == 1:
                targets = set()
                for index,coefficient in root_monomials(-pow(marks[i],-1,q) % q):
                    target = [0]*p
                    target[index] = coefficient
                    targets.add(tuple(target))
                special = len(slopes & targets)
            current.append((len(slopes),rational,special))
        rows.append(current)
    equal_numerator_marks = (441,0,0)
    distinct_numerator_marks = (882,0,None)
    expected = [[equal_numerator_marks] * 3]
    for wild in range(3):
        row = [distinct_numerator_marks] * 3
        row[wild] = equal_numerator_marks
        expected.append(row)
    assert rows == expected
    return rows


def count_normalized_root_matches():
    """Compare full H36 lifts with independent normalized column entries of sum one."""
    p, q = 7, 6287
    g, zeta, root_monomials = extension_root_monomials(p, q)
    triples = ordered_branches_mod_6287()
    one = (1,) + (0,) * (p-1)
    phases = [[pow(zeta, m*i, q) for i in range(p)] for m in range(p)]

    def multiply_monomial(vector, index, coefficient):
        # W^p=g, so coefficients wrapping around degree p acquire a factor g.
        return tuple(value * coefficient * (g if k < index else 1) % q
                     for k,value in enumerate(vector[p-index:] + vector[:p-index]))

    def multiply_denominator(vector, a, c, conjugate):
        ai, ac = a
        ci, cc = c
        term_a = multiply_monomial(vector, ai, ac * phases[conjugate][ai] % q)
        term_c = multiply_monomial(vector, ci, cc * phases[conjugate][ci] % q)
        return tuple((v+x+y) % q for v,x,y in zip(vector, term_a, term_c))

    def normalized(a, c):
        # Use the product of the six nonidentity conjugates divided by the norm.
        conjugates = one
        for m in range(1,p):
            conjugates = multiply_denominator(conjugates, a, c, m)
        norm = multiply_denominator(conjugates, a, c, 0)
        assert not any(norm[1:])
        if not norm[0]:
            return None
        inverse = pow(norm[0], -1, q)
        b1 = tuple(v * inverse % q for v in conjugates)
        b = b1, multiply_monomial(b1,*a), multiply_monomial(b1,*c)
        assert tuple(sum(row) % q for row in zip(*b)) == one
        return b

    counts = []
    for marks in ((1,1,1),(p,1,1),(1,p,1),(1,1,p)):
        actual = set()
        poles = 0
        for roots in triples:
            s = [delta * (1-r) % q for delta,r in zip(marks,roots)]
            inv = pow(s[0],-1,q)
            for a,c in product(root_monomials(s[1]*inv % q),root_monomials(s[2]*inv % q)):
                b = normalized(a,c)
                if b is None:
                    poles += 1
                else:
                    actual.add(b)
        columns = [set(col) for col in zip(*actual)]
        # The first two coordinates in the F_q basis index possible completions.
        shortlist = {}
        for z in columns[2]:
            shortlist.setdefault(z[:2], []).append(z)
        matches = set()
        for x,y in product(columns[0], columns[1]):
            key = (1-x[0]-y[0]) % q, (-x[1]-y[1]) % q
            for z in shortlist.get(key, ()):
                if all((x[k]+y[k]+z[k]) % q == 0 for k in range(2,p)):
                    matches.add((x,y,z))
        assert actual <= matches
        counts.append((marks, poles, len(actual), tuple(map(len,columns)),
                       len(matches), len(matches-actual)))
    assert counts == [
        ((1,1,1), 0, 882, (441,441,441), 882, 0),
        ((p,1,1), 0, 882, (441,882,882), 882, 0),
        ((1,p,1), 0, 882, (882,441,882), 882, 0),
        ((1,1,p), 0, 882, (882,882,441), 882, 0),
    ]
    return counts


def check_single_layer_new_prime_model():
    """Check a simple new-support point and all four marks at one rational prime."""
    p, layer, q = 5, 2, 2851
    assert isprime(q) and (q-1) % p**layer == 0
    generator = int(primitive_root(q))
    eta = pow(generator, 11*((q-1)//p**layer), q)
    zeta = pow(eta, p**(layer-1), q)
    assert pow(eta, p**layer, q) == 1 and zeta != 1
    u = 1423
    coords = (u, (1-u) % q, -eta % q)
    images = tuple(pow(x, p, q) for x in coords)
    assert sum(images) % q == 0
    total = sum(coords) % q
    linear = tuple((total-x) % q for x in coords)
    assert linear == (81, 75, 1)
    numerators = tuple((x+eta*side) % q for x, side in zip(coords, linear))
    denominators = tuple((side+eta*x) % q for x, side in zip(coords, linear))
    assert numerators == (2273, 2744, 0) and all(denominators)

    kappa = (2-zeta-pow(zeta, -1, q)) % q
    normalized = (1-kappa*linear[0]*linear[1]*pow(total, -3, q)) % q
    character_exponent = (q-1)//p
    character = pow(normalized, character_exponent, q)
    full_exponent = (q-1)//p**layer
    full_characters = [pow(normalized, full_exponent, q)]
    assert (generator, eta, zeta, kappa, normalized, character) == (
        2, 1348, 2744, 935, 1396, 2025)
    assert all(pow(x, character_exponent, q) == 1 for x in (p, *linear))

    least_root = {}
    for root in range(1, q):
        least_root.setdefault(pow(root, p, q), root)
    mark_rows = []
    for marks in ((1,1,1), (p,1,1), (1,p,1), (1,1,p)):
        # The last linear factor is 1, so dividing by delta_3 also checks the
        # two projective marked classes. The absolute factors all lift here.
        ratios = [(mark*side*pow(marks[2], -1, q)) % q
                  for mark, side in zip(marks[:2], linear[:2])]
        assert all(pow(value, character_exponent, q) == 1 for value in ratios)
        roots = tuple(least_root[mark*side % q] for mark, side in zip(marks, linear))
        product_root = roots[0]*roots[1]*roots[2] % q
        w = total*pow(product_root, -1, q) % q
        original = pow(w, 3, q)*normalized % q
        if marks == (1,1,1):
            original = original*pow(kappa, -1, q) % q
        residue = pow(original, character_exponent, q)
        assert residue == zeta
        mark_rows.append((marks, roots, original, residue))
        full_characters.append(pow(original, full_exponent, q))
    assert [row[2] for row in mark_rows] == [1602, 455, 502, 455]
    assert full_characters == [2244, 789, 1165, 789, 1165]
    assert all(pow(z, p, q) != 1 and pow(z, p**layer, q) == 1 for z in full_characters)

    # First Hensel step with third coordinate q-eta: its numerator is exactly q.
    modulus = q*q
    eta_error = (pow(eta, p**layer, modulus)-1)//q
    eta_derivative = p**layer*pow(eta, p**layer-1, q) % q
    lifted_eta = (eta-q*eta_error*pow(eta_derivative, -1, q)) % modulus
    derivative = p*(pow(u, p-1, q)-pow(1-u, p-1, q)) % q
    error = (pow(u, p, modulus)+pow(1-u, p, modulus)-pow(lifted_eta-q, p, modulus)) % modulus
    assert error % q == 0 and derivative == 2296
    lifted_u = (u-q*(error//q)*pow(derivative, -1, q)) % modulus
    lifted = (lifted_u, 1-lifted_u, q-lifted_eta)
    assert pow(lifted_eta, p**layer, modulus) == 1
    assert sum(pow(a, p, modulus) for a in lifted) % modulus == 0
    assert (lifted[2]+lifted_eta*(lifted[0]+lifted[1])) % modulus == q
    assert (lifted_eta, lifted_u) == (2430400, 5267220)
    return {"p": p, "b": layer, "q": q, "generator": generator, "eta": eta,
            "zeta": zeta, "u": u, "linear": linear, "kappa": kappa,
            "normalized_g": normalized, "normalized_character": character,
            "marks_roots_g_character": mark_rows, "full_characters": full_characters,
            "hensel_eta_u": (lifted_eta, lifted_u)}


def check_single_edge_without_collisions():
    """Check that both other edge parameters have even order at a maximal-symbol prime."""
    p, q = 5, 23801
    generator = int(primitive_root(q))
    assert isprime(q) and generator == 3
    eta = pow(generator, 9*((q-1)//25), q)
    zeta = pow(eta, p, q)
    u = 11145
    assert pow(eta, 25, q) == 1 and zeta != 1
    assert (pow(u, p, q)+pow(1-u, p, q)) % q == zeta
    assert p*(pow(u, p-1, q)-pow(1-u, p-1, q)) % q
    total = (1-eta) % q
    linear = ((total-u) % q, (u-eta) % q, 1)
    ratios = (-u*pow(linear[0], -1, q) % q, (u-1)*pow(linear[1], -1, q) % q)
    assert ratios == (21839, 10568)
    for x in ratios:
        assert pow(x, (q-1)//2, q) == q-1
        assert all(pow(x, (q-1)//r, q) != 1 for r in factorint(q-1))
    assert eta == 13270 and zeta == 21893 and linear == (23188, 21676, 1)
    kappa = (2-zeta-pow(zeta, -1, q)) % q
    normalized = (1-kappa*linear[0]*linear[1]*pow(total, -3, q)) % q
    assert normalized == 2142
    marks_and_roots = (
        ((1,1,1), (4538,698,1)), ((p,1,1), (7017,698,1)),
        ((1,p,1), (4538,8350,1)), ((1,1,p), (4538,698,1897)),
    )
    values = [normalized]
    for marks, roots in marks_and_roots:
        assert all(pow(t, p, q) == d*side % q for t,d,side in zip(roots,marks,linear))
        product_root = roots[0]*roots[1]*roots[2] % q
        original = normalized*pow(total*pow(product_root, -1, q), 3, q) % q
        if marks == (1,1,1):
            original = original*pow(kappa, -1, q) % q
        values.append(original)
    symbols = [pow(value, (q-1)//25, q) for value in values]
    assert symbols == [13102, 4228, 6603, 12159, 16006]
    assert all(pow(s, 25, q) == 1 and pow(s, p, q) != 1 for s in symbols)
    # Each embedding uses eta^j as primitive root; use the inverse of j
    # to express its local Hilbert symbol in the single common eta basis.
    coords = (u, (1-u) % q, -eta % q)
    aggregate = [1]*len(symbols)
    places = []
    conjugate_units = set()
    for j in range(1, 25):
        if j % p == 0:
            continue
        root = pow(eta, j, q)
        real_root = (2-pow(zeta, j, q)-pow(zeta, -j, q)) % q
        conjugate_units.add((1-real_root*linear[0]*linear[1]*pow(total, -3, q)) % q)
        zeros = sum((a+root*side) % q == 0 for a,side in zip(coords,linear))
        poles = sum((side+root*a) % q == 0 for a,side in zip(coords,linear))
        if zeros or poles:
            assert real_root == kappa
            places.append((j, zeros-poles))
            exponent = (poles-zeros)*pow(j, -1, 25) % 25
            aggregate = [a*pow(s, exponent, q) % q for a,s in zip(aggregate,symbols)]
    assert places == [(1,1), (24,-1)] and conjugate_units == {2142, 3009}
    assert aggregate == [21873, 11178, 2951, 23297, 9592]
    assert all(a == pow(s, -2, q) for a,s in zip(aggregate,symbols))
    return {"q": q, "eta": eta, "u": u, "other_ratios": ratios,
            "other_orders": (q-1, q-1), "full_characters": symbols,
            "rational_prime_symbols": aggregate}


def enumerate_small_denominator():
    """Enumerate the entire p=5, B=11 ordered divisor search, for all wild positions."""
    p, denominator = 5, 11
    r = p*denominator
    pivot = r**p//p
    signs = (-1,-1,1)
    by_position = []
    for i in range(3):
        j,k = [j for j in range(3) if j != i]
        counts = dict.fromkeys(("h","pairs","g","ordered","primitive","unitary",
                                "marked","k>=2","digit","Fermat"),0)
        survivors = []
        for h in range(1,2*r):
            if gcd(h,r) != 1 or h**p >= 2**p*pivot:
                continue
            if (i < 2 and h**p >= pivot) or (i == 2 and h**p <= pivot):
                continue
            counts["h"] += 1
            integer = abs(pivot-h**p)
            for dj in divisors(integer):
                for dk in divisors(integer//dj):
                    counts["pairs"] += 1
                    other_sum = signs[j]*dj+signs[k]*dk
                    g, rem = divmod(abs(other_sum),h)
                    if rem or not g:
                        continue
                    counts["g"] += 1
                    roots = [0]*3
                    roots[i], roots[j], roots[k] = r*g,dj,dk
                    marks = [1]*3
                    marks[i] = p
                    recovered = recover(p,roots,marks)
                    if recovered is None:
                        continue
                    (x,y,H), crosses = recovered
                    coords = (x,y,H)
                    if not 0 < x <= y < H:
                        continue
                    counts["ordered"] += 1
                    if gcd(x,y)*gcd(x,H)*gcd(y,H) != 1:
                        continue
                    counts["primitive"] += 1
                    if not all(c%n == 0 and gcd(c//n,n) == 1 for c,n in zip(coords,roots)):
                        continue
                    counts["unitary"] += 1
                    assert all(exact_on_support(n,cross) for n,cross in zip(roots,crosses))
                    depth = valuation(roots[i],p)
                    if valuation(coords[i],p) != depth or coords[j]*coords[k] % p == 0:
                        continue
                    counts["marked"] += 1
                    assert (H-y,H-x,x+y) == tuple(n**p//b for n,b in zip(roots,marks))
                    assert gcd(abs(other_sum),roots[i]) == g
                    error = x**p+y**p-H**p
                    digit = valuation(h-2*denominator,p)
                    counts["k>=2"] += depth >= 2
                    counts["digit"] += depth >= 2 and digit == 2*depth-2
                    counts["Fermat"] += error == 0
                    survivors.append((tuple(roots),h,g,depth,digit,error))
        by_position.append((counts,survivors))
    assert [tuple(c.values()) for c,_ in by_position] == [
        (29,3588,256,3,1,0,0,0,0,0),
        (29,3588,256,1,1,1,1,1,0,0),
        (29,4710,102,5,1,0,0,0,0,0),
    ]
    assert by_position[1][1] == [
        ((137,275,232),19,5,2,0,-14017556148468435180552550847327623767833867042560000000000)
    ]
    return by_position


def check_normalized_prime_and_later_layers():
    p, b, prime = 37, 2, 260111
    eta, u = 129792, 73424
    assert isprime(prime)
    assert pow(eta, p**b, prime) == 1 and pow(eta, p, prime) != 1
    assert (pow(u, p, prime) + pow(1 - u, p, prime) - pow(eta, p, prime)) % prime == 0
    scale = pow(1 - eta, -1, prime)
    coordinates = [(a * scale) % prime for a in (-eta, u, 1 - u)]
    gaps = [(1 - a) % prime for a in coordinates]
    assert [pow(root, p, prime) for root in (671, 16509, 1349)] == gaps
    zeta = pow(eta, p, prime)
    kappa = 2 - zeta - pow(zeta, -1, prime)
    tested = (1 - kappa * gaps[0] * gaps[1] * gaps[2]) % prime
    character = pow(tested, (prime - 1) // p**b, prime)
    assert (tested, character, pow(character, p, prime)) == (6031, 213464, 202612)
    assert pow(character, p**b, prime) == 1

    # Lift the primitive residue, then perturb it at a prescribed exact depth.
    for depth in (1, 2, 3):
        modulus = prime**(depth + 1)
        lifted_root = pow(eta, prime**depth, modulus)
        ratio = lifted_root + prime**depth
        assert valuation(pow(ratio, p**b, modulus) - 1, prime) == depth
        for level in (b + 1, b + 2, b + 4):
            step = pow(ratio, p**(level - 1), modulus)
            cyclotomic = sum(pow(step, j, modulus) for j in range(p)) % modulus
            assert valuation(cyclotomic - p, prime) == depth
    return prime, p**b, tested, character


def check_fixed_field_projection():
    # This is the H65 local fibre; no hypothesis about a global point or its d is needed.
    prime, high_order, tested, character = check_normalized_prime_and_later_layers()
    p, eta = 37, 129792
    zeta = pow(eta, p, prime)
    assert high_order == p**2
    zero_unit = pow(tested, (prime-1)//p, prime)
    assert zero_unit == pow(character, p, prime) == 202612
    assert int(n_order(zero_unit, prime)) == p
    # Write the two local readings in one basis. At the pole eta reduces to
    # its inverse, which reverses the sign of the exponent a second time.
    def root_exponent(value, root, order):
        return next(j for j in range(order) if pow(root, j, prime) == value)

    high_zero = root_exponent(character, eta, high_order)
    high_pole = root_exponent(character, pow(eta, -1, prime), high_order)
    fixed_zero = root_exponent(zero_unit, zeta, p)
    fixed_pole = root_exponent(zero_unit, pow(zeta, -1, prime), p)
    assert (high_zero+high_pole) % high_order == (fixed_zero+fixed_pole) % p == 0
    assert high_zero % p == fixed_zero
    paired = []
    for e in (1, 2, p, p**2):
        high_pair = pow(eta, e*(high_pole-high_zero), prime)
        fixed_pair = pow(zeta, e*(fixed_pole-fixed_zero), prime)
        assert pow(high_pair, p, prime) == fixed_pair == pow(zero_unit, -2*e, prime)
        assert (int(n_order(high_pair, prime)) == high_order) == (e % p != 0)
        paired.append(fixed_pair)
    assert paired == [221590, 194297, 1, 1]
    return prime, character, zero_unit, tuple(paired)


def check_fixed_cyclotomic_quotients():
    # Integral multiplication matrices in the basis 1,z,z^2,z^3 of Z[zeta_5].
    p = 5
    identity = Matrix.eye(4)
    z = Matrix([[0, 0, 0, -1], [1, 0, 0, -1],
                [0, 1, 0, -1], [0, 0, 1, -1]])
    assert z**p == identity and (identity-z).det() == p
    # P is a test integer for the H77 truncation, not an actual Fermat-point P_i.
    examples = (
        (276, 71, 1, 11, {5: 1, 11: 6, 881: 1}),
        (3, 2, 2, 101, {101: 1, 39756701: 1}),
    )
    rows = []
    for a, denominator, b, test_integer, factors in examples:
        n = p**(b-1)
        assert denominator > 1 and gcd(a, denominator) == 1
        an, bn = a**n, denominator**n
        alpha = an*identity-bn*z
        layer = sum(an**(4-j)*bn**j for j in range(5))
        assert alpha.det() == layer and factorint(layer) == factors
        wild = int((a-denominator) % p == 0 and a*denominator % p != 0)
        u = (identity-z).inv()*alpha if wild else alpha
        assert all(entry.is_Integer for entry in u)
        u = Matrix(4, 4, [int(entry) for entry in u])
        modulus = layer//p**wild
        assert u.det() == modulus and gcd(modulus, p*denominator) == 1
        root = an*pow(bn, -1, modulus) % modulus
        assert sum(pow(root, j, modulus) for j in range(5)) % modulus == 0
        evaluation = Matrix([[pow(root, j, modulus) for j in range(4)]])
        # Multiplication by u lands in the evaluation kernel. Their indices
        # agree, since evaluation onto Z/modulus sends 1 to 1.
        assert all(entry % modulus == 0 for entry in evaluation*u)

        for bound in (1, 2):
            common = gcd(modulus, test_integer**(p*bound))
            ideal = hermite_normal_form(u.row_join(common*identity))
            assert ideal.det() == common and all(entry % common == 0 for entry in evaluation*ideal)
            residual, all_artin, common_artin, retained_artin = 1, 0, 0, 0
            for prime, e in factors.items():
                if prime == p:
                    assert e == wild == 1
                    continue
                oriented = root % prime
                assert int(n_order(a*pow(denominator, -1, prime) % prime, prime)) == p**b
                assert [j for j in range(1, p) if (an-bn*pow(oriented, j, prime)) % prime == 0] == [1]
                t = valuation(test_integer, prime)
                retained = max(e-p*bound*t, 0)
                assert valuation(modulus//common, prime) == retained
                residual *= prime**retained
                # Frobenius in Q(zeta_5, 2^(1/5)); express each local value in
                # the same abstract zeta_5 basis via its own oriented reduction.
                value = pow(2, (prime-1)//p, prime)
                exponent = next(j for j in range(p) if pow(oriented, j, prime) == value)
                all_artin += e*exponent
                common_artin += valuation(common, prime)*exponent
                if retained:
                    retained_artin += e*exponent
            assert residual == modulus//common
            assert (all_artin-common_artin-retained_artin) % p == 0
            rows.append((a, denominator, b, wild, bound, common, residual, retained_artin % p))
    return rows


def certify_prime(q):
    # SymPy uses deterministic Miller-Rabin below 2^64. For larger factors
    # certify the full order q-1 of an explicit unit, recursively checking q-1.
    if q < 2**64:
        assert isprime(q)
        return
    factors = factorint(q-1)
    assert prod(r**e for r, e in factors.items()) == q-1
    unit = int(primitive_root(q))
    assert pow(unit, q-1, q) == 1
    for r in factors:
        certify_prime(int(r))
        assert pow(unit, (q-1)//r, q) != 1


def cofactor_row_at_three(a, denominator, b, cofactors, precisions, tame_primes):
    """Sum arithmetic Frobenius exponents in the zero-prime orientation."""
    p = 3
    an, bn = a**(p**(b-1)), denominator**(p**(b-1))
    layer = an*an+an*bn+bn*bn
    wild = int((a-denominator) % p == 0)
    remaining = layer//p**wild
    assert gcd(a, denominator) == 1 and remaining % p != 0
    totals = [0]*len(cofactors)
    for prime in tame_primes:
        certify_prime(prime)
        assert remaining % prime == 0
        e = valuation(remaining, prime)
        remaining //= prime**e
        ratio = a*pow(denominator, -1, prime) % prime
        assert int(n_order(ratio, prime)) == p**b
        for s, (cofactor, h) in enumerate(zip(cofactors, precisions)):
            order = p**h
            oriented = pow(ratio, p**(b-h), prime)
            symbol = pow(cofactor, (prime-1)//order, prime)
            exponent = next(j for j in range(order) if pow(oriented, j, prime) == symbol)
            totals[s] = (totals[s]+e*exponent) % order
    assert remaining == 1
    return tuple(totals)


def check_rational_cofactor_sign_and_matrix():
    # Genuine factorizations and residue symbols of independent rational inputs.
    # These triples only reproduce the local incidences; they are not Fermat points.
    p = 3
    cofactors = (7, 13, 19)
    depths = tuple(valuation(r-1, p) for r in cofactors)
    unit_digits = tuple((r-1)//p**h % p for r, h in zip(cofactors, depths))
    assert depths == (1, 1, 2) and unit_digits == (2, 1, 2)
    # log(1+y)/3 mod 9 for 3|y: the terms y, -y^2/2, y^3/3
    # suffice because every later term has 3-adic valuation at least three.
    def logarithm_over_three(r):
        y = r-1
        residue = (y-y*y*pow(2, -1, 27)+y**3//3) % 27
        return residue//3

    tame_at_7 = (1621, 3727, 3368791, 70722308812401674174993533367023)
    tame_at_7_over_3 = (163, 819882725551507, 32311328914424139883100051599)
    sign_rows = []
    for den, wild, primes in ((1, 0, tame_at_7), (3, 1, tame_at_7_over_3)):
        inputs = (7,) if wild else (7, 19)
        if not wild:
            assert pow(7, 3, 19) == 1 and 7 % 19 != 1
        row = cofactor_row_at_three(7, den, 4, inputs, (2,)*len(inputs), primes)
        expected = tuple(((r == 7)+wild)*logarithm_over_three(r) % 9 for r in inputs)
        assert row == expected and row != tuple(-x % 9 for x in expected)
        sign_rows.append(row)

    first_edges = (
        (49, 64, (271, 487, 303859, 32046463, 92468566625599)),
        (14, 3, (307261, 1389305056230397)),
    )
    remaining_edges = ((13, 10, (41353302108319131043,)),
                       (19, 31, (14419, 16360114852035890246863)))
    matrices = []
    wild_line = {tuple(k*c % p for c in unit_digits) for k in range(p)}
    for wild_index, first_edge in enumerate(first_edges):
        rows = []
        for i, (a, den, primes) in enumerate((first_edge, *remaining_edges)):
            twist = wild_index*int(i == 0)
            assert (den % p == 0 if twist else (a-den) % p == 0)
            for s, r in enumerate(cofactors):
                ratio = a*pow(den, -1, r) % r
                assert (ratio == 0 if i == s else ratio != 1 and pow(ratio, p, r) == 1)
            exponents = cofactor_row_at_three(a, den, 3, cofactors, depths, primes)
            assert all(value % p**(h-1) == 0 for value, h in zip(exponents, depths))
            row = tuple(value//p**(h-1) for value, h in zip(exponents, depths))
            assert row == tuple(((i == s)+twist)*c % p for s, c in enumerate(unit_digits))
            rows.append(row)
        assert Matrix(rows).det() % p == (1+wild_index)*unit_digits[0]*unit_digits[1]*unit_digits[2] % p
        row_sum = tuple(sum(col) % p for col in zip(*rows))
        assert {tuple(k*v % p for v in row_sum) for k in range(p)} == wild_line
        relations = []
        for coeffs in product(range(p), repeat=3):
            value = tuple(sum(k*v for k, v in zip(coeffs, col)) % p for col in zip(*rows))
            if value in wild_line:
                relations.append(coeffs)
        assert relations == [(k, k, k) for k in range(p)]
        matrices.append((tuple(rows), row_sum))
    return tuple(sign_rows), tuple(matrices)


def check_mixed_cofactor_and_root_character():
    """Factor a whole first visible layer at three edges of one integer model."""
    p, m, b, q = 3, 2, 3, 19
    coords = (19, 37, -50)
    total = sum(coords)
    lines = tuple(total-a for a in coords)
    ratios = tuple(Fraction(-a, side) for a, side in zip(coords, lines))
    assert ratios == (Fraction(19, 13), Fraction(37, 31), Fraction(25, 28))
    assert all(gcd(a, c) == 1 for a, c in zip(coords, coords[1:]+coords[:1]))
    assert all((x.numerator-x.denominator) % p == 0 for x in ratios)
    assert valuation(lines[2], 2) == p*valuation(abs(coords[2]), 2) == 3
    assert q % p**m == 1 and all(side % q for side in lines)
    q_residues = tuple(x.numerator*pow(x.denominator, -1, q) % q for x in ratios)
    assert q_residues[0] == 0 and all(n_order(r, q) == p for r in q_residues[1:])

    # Evaluate Y=(eta B-A)/(B-eta A) in F_2[eta]/Phi_27(eta).
    # The final ratio A/B has a pole. Its Y is eta^(-1), with negative sign
    # in the exponent, while Y for either finite unit ratio is 1 here.
    z = symbols("z")
    phi = Poly(cyclotomic_poly(p**b, z), z, modulus=2)
    assert n_order(2, p**b) == phi.degree()
    for i, x in enumerate(ratios):
        a, den = x.numerator, x.denominator
        numerator = Poly(den*z-a, z, modulus=2)
        denominator = Poly(den-a*z, z, modulus=2)
        assert denominator.gcd(phi).degree() == 0
        if i == 2:
            assert den % 2 == 0 and a % 2 == 1
            numerator *= Poly(z, z, modulus=2)
        else:
            assert a % 2 == den % 2 == 1
        assert ((numerator-denominator) % phi).is_zero

    # All tame factors of Phi_27(A,B); the helper certifies primality,
    # exhausts the factorization and counts each residue with multiplicity.
    tame = ((109, 329240817105918709231),
            (271, 5077, 11071, 294494779, 1562352193),
            (271, 1459, 1567, 315037, 284868047773))
    # q*2^6 and q/2^3 differ by a rational ninth power. Compute the mixed
    # column directly as a third input, independently of subtracting columns.
    radicand = q*2**6
    rows = [cofactor_row_at_three(x.numerator, x.denominator, b,
                                  (q, 2**p, radicand), (m, m, m), primes)
            for x, primes in zip(ratios, tame)]
    positive, root_prime, mixed = tuple(zip(*rows))
    assert (positive, root_prime, mixed) == ((6, 0, 0), (0, 0, 3), (6, 0, 6))
    assert mixed == tuple((u-v) % p**m for u, v in zip(positive, root_prime))
    normalized = tuple(e//p * pow(positive[0]//p, -1, p) % p for e in mixed)
    assert normalized == (1, 0, 1) and all(e % p == 0 for e in mixed)
    assert Fraction(-q, 2**p)-1 == Fraction(-27, 8)
    assert pow(radicand, p-1, p**(m+1)) == 1

    # A unit D of Q_p has a p^m-th root exactly when D^(p-1)=1 mod p^(m+1).
    # Check the digit cancellation also at two exponents in the manuscript.
    local_checks = []
    for p, q in ((37, 5477), (2147483867, 295147965377617516097)):
        certify_prime(p)
        certify_prime(q)
        assert (q-1) % p**m == 0
        modulus = p**(m+1)
        q_digit = (pow(q, p-1, modulus)-1)//p**m
        two_digit = (pow(2, p*(p-1), modulus)-1)//p**m
        assert q_digit % p and two_digit % p
        mixed_unit = pow(q, two_digit, modulus)*pow(2, -p*q_digit, modulus) % modulus
        assert pow(mixed_unit, p-1, modulus) == 1
        local_checks.append((p, q, q_digit, two_digit, mixed_unit))
    return positive, root_prime, mixed, normalized, local_checks


def check_three_root_cofactor_residues():
    """Check all four markings and the simple oriented zero over F_21001."""
    p, q, generator, u = 5, 21001, 11, 362
    certify_prime(q)
    assert n_order(generator, q) == q-1
    eta = pow(generator, 168*123, q)
    zeta = pow(eta, p, q)
    assert (eta, zeta, n_order(eta, q)) == (5467, 17055, 125)
    coords = (u, (1-u) % q, -eta % q)
    lines = tuple((sum(coords)-a) % q for a in coords)
    assert sum(pow(a, p, q) for a in coords) % q == 0
    derivative = p*(pow(u, p-1, q)-pow(1-u, p-1, q)) % q
    assert derivative == 20486 and lines == (15173, 15896, 1)
    ratios = tuple(-a*pow(side, -1, q) % q for a, side in zip(coords, lines))
    assert ratios == (1391, 18907, eta)
    assert tuple(n_order(x, q) for x in ratios) == (7000, 7000, 125)
    assert [i for i, x in enumerate(ratios) if pow(x, p, q) == zeta] == [2]
    marks_and_roots = (((1, 1, 1), (773, 755, 1)), ((p, 1, 1), (1619, 755, 1)),
                       ((1, p, 1), (773, 2179, 1)), ((1, 1, p), (773, 755, 5714)))
    residues = []
    for marks, roots in marks_and_roots:
        assert all(pow(t, p, q) == d*side % q for t,d,side in zip(roots, marks, lines))
        symbols_row = tuple(pow(a*pow(t, -1, q), (q-1)//p, q) for a,t in zip(coords, roots))
        assert all(n_order(c, q) == p for c in symbols_row)
        residues.append(symbols_row)
    assert residues == [(17265, 18938, 13032), (13767, 18938, 13032),
                        (17265, 17265, 13032), (17265, 18938, 18938)]
    # A first-order lift displays order exactly one for the product, since
    # its other factors and both denominators are units.
    modulus = q*q
    eta_error = (pow(eta, p**3, modulus)-1)//q
    lifted_eta = (eta-q*eta_error*pow(p**3*pow(eta, p**3-1, q), -1, q)) % modulus
    shifted = (lifted_eta-q) % modulus
    error = (pow(u, p, modulus)+pow(1-u, p, modulus)-pow(shifted, p, modulus)) % modulus
    assert error % q == 0 and pow(lifted_eta, p**3, modulus) == 1
    lifted_u = (u-q*(error//q)*pow(derivative, -1, q)) % modulus
    lifted = (lifted_u, 1-lifted_u, -shifted)
    assert sum(pow(a, p, modulus) for a in lifted) % modulus == 0
    lifted_ratios = [-a*pow(sum(lifted)-a, -1, modulus) % modulus for a in lifted]
    lifted_zeta = pow(lifted_eta, p, modulus)
    product_value = (prod(lifted_zeta-pow(x, p, modulus) for x in lifted_ratios) *
                     pow(lifted_zeta*(lifted_zeta-1)**2, -1, modulus)) % modulus
    assert product_value % q == 0 and product_value != 0
    return residues, product_value//q


def check_one_input_on_three_primes():
    # Three independent integers constructed by CRT, with specified original
    # multiplicities. Only local data at these primes and the cofactors are imposed.
    p, b = 37, 4
    cofactors = (149, 5477, 223)
    primes = (11244967, 41231543, 142436237)
    multiplicities = (1, 37, 1)
    delta = sum(valuation(r-1, p)-1 for r in cofactors)
    assert delta == sum(valuation(e, p) for e in multiplicities) == 1
    assert all(isprime(q) for q in (*cofactors, *primes))
    rows = []
    for i, (prime, e) in enumerate(zip(primes, multiplicities)):
        assert (prime-1) % p**b == 0
        generator = int(primitive_root(prime))
        root = pow(generator, (prime-1)//p**b, prime)
        modulus = prime**(e+1)
        lift = pow(root, prime**e, modulus)
        assert pow(lift, p**b, modulus) == 1
        at_cofactors = [0 if s == i else pow(int(primitive_root(r)), (r-1)//p, r)
                        for s, r in enumerate(cofactors)]
        x = int(crt((modulus, p, *cofactors), (lift+prime**e, 1, *at_cofactors))[0])
        assert x % p == 1 and all(x % r == v for r, v in zip(cofactors, at_cofactors))
        assert int(n_order(x % prime, prime)) == p**b
        assert valuation(pow(x, p**b, modulus)-1, prime) == e
        # The lower p-power cyclotomic factors are units at this prime.
        low_root = pow(x, p**(b-1), prime)
        row = tuple(next(k for k in range(p)
                         if pow(low_root, k, prime) == pow(r, (prime-1)//p, prime))
                    for r in cofactors)
        rows.append(row)
    assert Matrix(rows).det() % p and rows == [(22,24,35), (19,4,13), (0,32,21)]
    failed = []
    for t in range(1, p+1):
        works = []
        for row, prime, e in zip(rows, primes, multiplicities):
            common_input = cofactors[0]*pow(cofactors[1], t, prime)*pow(cofactors[2], t*t, prime)
            weighted = pow(common_input, e*((prime-1)//p**b), prime)
            target = p**(b-valuation(e, p))
            full_order = pow(weighted, target, prime) == 1 and pow(weighted, target//p, prime) != 1
            assert full_order == ((row[0]+t*row[1]+t*t*row[2]) % p != 0)
            works.append(full_order)
        if not all(works):
            failed.append(t)
    assert failed == [2,3,17,28,32,37] and p-len(failed) == 31
    return tuple(rows), tuple(failed), p-len(failed)


def check_common_cofactor_modulus():
    # This CRT point imposes cofactor-prime data modulo V^3. Its integer Fermat error is nonzero.
    p = 5
    support = ((101, 1), (151, 2), (251, 1))
    v = prod(q**e for q, e in support)
    modulus = v**3
    local_moduli = [q**(3*e) for q, e in support]
    residues = [[], [], []]
    for i, ((q, e), local) in enumerate(zip(support, local_moduli)):
        assert isprime(q) and (q-1) % p == 0
        root = pow(int(primitive_root(q)), (q-1)//p, q)
        eta = pow(root, q**(3*e-1), local)
        assert eta % q != 1 and pow(eta, p, local) == 1
        for j in range(3):
            residues[j].append((q**e, -eta, 1)[(j-i) % 3])
    coords = [int(crt(local_moduli, row)[0]) for row in residues]
    coords[2] -= modulus
    for i, ((q, e), local) in enumerate(zip(support, local_moduli)):
        assert valuation(coords[i], q) == e
        assert all((a-residues[j][i]) % local == 0 for j, a in enumerate(coords))
    error = sum(a**p for a in coords)
    assert error % modulus == 0 and error % 13 == 4

    total = sum(coords)
    e2 = sum(coords[i]*coords[(i+1) % 3] for i in range(3))
    assert gcd(total*e2*prod(total-a for a in coords), v) == 1
    omega = p*prod(coords)*total*pow(e2, -2, v**2) % v**2
    ratios = [-a*pow(total-a, -1, modulus) % modulus for a in coords]
    roots = [pow(x, p, v**2) for x in ratios]
    coefficients = (-prod(roots), sum(roots[i]*roots[(i+1) % 3] for i in range(3)),
                    -sum(roots), 1)
    coefficients = tuple(c % v**2 for c in coefficients)
    assert coefficients == (0, (1-omega) % v**2, (omega-2) % v**2, 1)
    assert coefficients == (0, 99964197104362266, 234152346244116534, 1)

    readings = []
    for m in range(1, 6):
        # Rational norm p^(-2) prod_i Phi_{p^(m+1)}(x_i), evaluated modulo V^3.
        # Its denominator is a unit, so both gcds here are exactly numerator gcds.
        value = prod(sum(pow(x, j*p**m, modulus) for j in range(p)) for x in ratios)
        value = value*pow(p*p, -1, modulus) % modulus
        phi = (p-1)*p**(m-1)
        assert (value-1+phi//2*omega) % v**2 == 0
        assert gcd(value-1, modulus) == v
        if readings:
            previous = readings[-1]
            difference = value-pow(previous, p, modulus)
            assert gcd(difference, modulus) == v**2
            for i, ((q, e), local) in enumerate(zip(support, local_moduli)):
                assert valuation(value-1, q) == e and valuation(difference, q) == 2*e
                # At the previous layer n=p^(m-2). Units allow us to check the
                # quadratic coefficient itself, not only its valuation.
                n = p**(m-2)
                coefficient = p*(p-1)*(p*p-1)*n*n//24
                corrections = [pow(ratios[j], p, local)-1 for j in range(3) if j != i]
                expected = 1+coefficient*sum(t*t for t in corrections)
                assert (value*pow(previous, -p, local)-expected) % local == 0
        readings.append(value)
    return v, error % 13, coefficients, len(readings), (v, v**2)


def check_first_case_real_bounds_model():
    p, multiplier = 37, 25054
    roots = (214148, 46188637761, 51553901753)
    u, v, d = roots
    assert d - v == multiplier * u and gcd(v, d) == 1
    assert pow(multiplier, p, v * d) == 1

    coords, crosses = recover(p, roots, (1, 1, 1))
    x, y, height = coords
    assert (height-y, height-x, x+y) == (u**p, v**p, d**p)
    assert 0 < x <= y < height and x*y*height % p != 0
    assert gcd(x, y) == gcd(x, height) == gcd(y, height) == 1
    for n, a, cross in zip(roots, coords, crosses):
        assert a % n == 0 and a//n > 1 and gcd(n, a//n) == 1
        assert exact_on_support(n, cross)

    xp, yp, hp = x**p, y**p, height**p
    assert 2*height > (p+1)**p and x+y > height
    assert xp >= height**(p-1) and 2*xp <= hp <= 2*yp
    primes = (5, 19, 21871)
    assert all(isprime(q) and (a//n) % q == 0 for a, n, q in zip(coords, roots, primes))
    residues = tuple((xp+yp-hp) % q for q in primes)
    assert residues == (2, 4, 6613)
    # H29 would require (u+d-v)^p < 4*p*u^p.
    assert (u+d-v)**p >= 4*p*u**p
    return roots, residues


def check_cumulative_rational_tests():
    p, base, x, offset = 5, 2, 2**10, 1
    z = symbols("z")
    phi = Poly(cyclotomic_poly(p, z), z)
    clipped_orders = []
    for b in (1, 2, 3):
        layer = int(phi.eval(x**(p**(b-1))))
        positive = int(phi.eval(base**(p**b)))
        negative = int(phi.eval(-base**(p**b)))
        assert positive * negative == layer and gcd(positive, negative) == 1

        first = Fraction(1)
        second = Fraction(1)
        separate_numerators = 1
        for r in range(1, b + offset + 1):
            value = base**(p**r)
            first *= Fraction((value-1)**2, value+1)
            factor = Fraction(int(phi.eval(value)), value-1)
            second *= factor
            separate_numerators *= factor.numerator

        # Counting numerators separately retains a factor cancelled between layers.
        assert gcd(layer, separate_numerators) == positive
        row = []
        for m in (1, 2, 3):
            first_gcd = gcd(layer**m, first.numerator)
            second_gcd = gcd(layer**m, second.numerator)
            exponent = min(2, m)
            assert first_gcd == positive**exponent and second_gcd == 1
            assert gcd(negative, first.numerator) == 1
            row.append((exponent, 0))
        clipped_orders.append(tuple(row))
    return clipped_orders


def check_small_coindex_periods():
    p, phase, phase_period, width, bound = 5, 2, 3, 1, 4
    witnesses = []
    for shift in range(width + 1):
        for coindex in range(1, bound + 1):
            initial = 1 + coindex*p**(phase+shift)
            prime = int(min(factorint(initial)))
            order = int(n_order(p, prime)) if prime > 2 else 1
            witnesses.append((shift, coindex, prime, order))

    limit = 1 + bound*p**(phase+width)
    full_step = phase_period * lcm(*range(1, limit + 1))
    small_step = lcm(phase_period, *(order for _, _, _, order in witnesses))
    assert full_step % small_step == 0
    for step in (small_step, 2*small_step, full_step):
        b = phase + step
        assert b % phase_period == phase % phase_period
        for shift, coindex, prime, order in witnesses:
            assert step % order == 0
            assert (1 + coindex*pow(p, b+shift, prime)) % prime == 0
            # b > phase makes the certified factor strictly smaller than the candidate.
            assert prime <= 1 + coindex*p**(phase+shift) and b > phase
    return small_step, tuple((shift, k, q) for shift, k, q, _ in witnesses)


def two_prime_norm_models():
    # Genuine integer coordinates with the prescribed local reductions. The
    # Fermat equality is asserted only modulo q, not over the integers.
    return (
        (7, 13, (-91,-40,209),
         ((37628321721895030663,), (3943,14851,427226465393228202177799),
          (3727,2074391047,25339283101398432332395380583))),
        (13, 7, (-91,-37,86),
         ((37628321721895030663,), (5630017852243927175796978643,),
          (18307,13242230137,459007058236632121))),
    )


def check_two_prime_norm_obstructions():
    p = 3
    def log_at(v, integer):
        g = int(primitive_root(v))
        return next(j for j in range(v-1) if pow(g, j, v) == integer % v)

    models = two_prime_norm_models()
    z = symbols("z")
    failures = []
    for q, r, coords, factorizations in models:
        error = sum(a**p for a in coords)
        assert error and error % q == 0
        ratios = [Fraction(-a, sum(coords)-a) for a in coords]
        marked = {}
        for i, (x, primes) in enumerate(zip(ratios, factorizations)):
            a, b = x.as_integer_ratio()
            if i == 0:
                assert a % q == b % r == 0
            else:
                assert pow(a, p, q) == pow(b, p, q) and a % q != b % q
                assert a % r == b % r != 0
            tame, wild = divmod(a**18+a**9*b**9+b**18, p)
            assert wild == 0 and tame % p != 0
            for v in (q, r):
                assert (log_at(v, tame)+(i == 0)*log_at(v, p)) % p == 0  # H93
            remaining = tame
            for ell in primes:
                certify_prime(ell)
                e = valuation(remaining, ell)
                assert e > 0
                remaining //= ell**e
                place = pow(a*pow(b, -1, ell), p, ell)
                assert int(n_order(place, ell)) == 9
                over = marked.setdefault(ell, {})
                over[place] = over.get(place, 0)+e
            assert remaining == 1
        # Check u/bar(u) in the whole ring F_v[z]/Phi_9, at every marking.
        for v, exponent in ((q,1), (r,8)):
            phi = Poly(z**6+z**3+1, z, modulus=v)
            def numerator(root):
                return prod(x.numerator**3-root*x.denominator**3 for x in ratios)
            # All three edges are nonwild; u is divided by (1-z)^3.
            check = numerator(z)*(1-z**8)**3 + z**exponent*numerator(z**8)*(1-z)**3
            assert Poly(check, z, modulus=v).rem(phi).is_zero  # H92
        allowed = {}
        for ell, over in marked.items():
            n = gcd(*over.values())
            u, w = n*log_at(q, ell), n*log_at(r, ell)
            allowed[ell] = tuple(t for t in (1,2) if (u-t*w) % p == 0)
        if q == 7:
            assert allowed[14851] == ()
            failures.append((14851,))
        else:
            assert all(allowed.values())
            assert allowed[37628321721895030663] == (1,) and allowed[18307] == (2,)
            failures.append((37628321721895030663,18307))

    # A compatible principal ideal in Q(zeta_9). The H91 ideal-orbit equality
    # below tests the exponent lattice, without computing a class group.
    norm = 14**6+14**3*13**3+13**6
    assert norm == 18384913 == 19*967627 and isprime(967627)
    assert all((log_at(7,t)-log_at(13,t)) % p == 0 for t in (3,19,967627))
    # For v=14-13*zeta the two reductions are zeta and 1, respectively.
    assert 14 % 7 == 0 and -13 % 7 == 14 % 13 == 1
    favorable_powers = [n for n in range(1,p+1)
                        if any((a+n) % p == a % p == 0 for a in range(p))]
    assert favorable_powers == [3]
    for position in range(p):
        orbit = [int(j == position) for j in range(p)]
        difference = [v-int(j == 0) for j,v in enumerate(orbit)]
        partials = [sum(difference[:j+1]) for j in range(p)]
        assert difference == [partials[j]-partials[j-1] for j in range(p)]

    # H94 finite local tests at unequal depths, in both orders. At m=4 all
    # rational units at v become p^k_v-th powers in its residue field.
    thresholds = []
    for q,r in ((7,19),(19,7)):
        kq, kr = valuation(q-1,p), valuation(r-1,p)
        m, d = 4, max(kq,kr)
        for v,k in ((q,kq),(r,kr)):
            f = int(n_order(v,p**m))
            assert valuation((v**f-1)//(v-1),p) == m-k >= k
        levels = []
        for n in range(1,p**d+1):
            necessary = any((a+2*n) % p**kq == a % p**kr == 0 for a in range(p**d))
            sufficient = any((a+n) % p**kq == a % p**kr == 0 for a in range(p**d))
            assert necessary == sufficient == (n % p**min(kq,kr) == 0)
            if sufficient:
                levels.append(n)
        assert levels == [3,6,9]
        # Actual ray characters; increasing an oriented multiplicity by p
        # subtracts one from the unramified valuation threshold, down to zero.
        orders = []
        for ell in (541,3727,339769):
            theta = (p**(d-kq)*log_at(q,ell)-p**(d-kr)*log_at(r,ell)) % p**d
            order = p**d//gcd(p**d,theta)
            for weight in (1,p,p*p):
                exponent = valuation(order,p)
                A = max(0,exponent-valuation(weight,p))
                first = next(n for n in range(1,p**d+1) if n*weight*theta % p**d == 0)
                adjusted = next(n for n in levels if n*weight*theta % p**d == 0)
                assert (first,adjusted) == (p**A,p**max(A,min(kq,kr)))
            orders.append(order)
        thresholds.append((kq,kr,min(levels),tuple(orders)))
    return failures, norm, thresholds


def check_auxiliary_character_on_actual_support():
    """Cancel both incompatible H90 examples on every support prime and at 3."""
    def characters(v, generator, arguments):
        certify_prime(v)
        assert n_order(generator, v) == v-1 and valuation(v-1, 3) == 1
        omega = pow(generator, (v-1)//3, v)
        logs = {1: 0, omega: 1, omega*omega % v: 2}
        return tuple(logs[pow(n, (v-1)//3, v)] for n in arguments)

    generators = {7: 3, 13: 2}
    all_tests = {}
    examples = []
    for model, (aux, generator) in zip(two_prime_norm_models(), ((65617, 13), (5623, 5))):
        q, r, coordinates, factors_by_edge = model
        support = {3: None}
        for c, factors in zip(coordinates, factors_by_edge):
            x = Fraction(-c, sum(coordinates)-c)
            a, b = x.as_integer_ratio()
            layer = a**18+(a*b)**9+b**18
            assert valuation(layer, 3) == 1
            remaining = layer//3
            for ell in factors:
                certify_prime(ell)
                multiplicity = valuation(remaining, ell)
                assert multiplicity > 0
                remaining //= ell**multiplicity
                support[ell] = None
            assert remaining == 1
        arguments = tuple(support)
        assert aux not in (*arguments, q, r)
        zq = characters(q, generators[q], arguments)
        zr = characters(r, generators[r], arguments)
        theta0 = tuple((u-v) % 3 for u,v in zip(zq, zr))
        auxiliary = characters(aux, generator, arguments)
        # A single sign works at once for the complete list; no row-by-row
        # choice of orientation or multiplicity is needed.
        assert any(theta0) and all((u-v) % 3 == 0 for u,v in zip(theta0, auxiliary))
        examples.append((q, r, aux, generator, -1, arguments, theta0))
        all_tests.update(support)

    # In the union use the fixed numerical ordering 7,13 for both models.
    # Reversing q,r in the second example multiplies the entire character by
    # -1 and leaves its kernel and every splitting condition unchanged.
    common, generator = 1752187, 5
    arguments = tuple(all_tests)
    assert len(arguments) == 12 and common not in (*arguments, 7, 13)
    z7 = characters(7, generators[7], arguments)
    z13 = characters(13, generators[13], arguments)
    z_common = characters(common, generator, arguments)
    theta0 = tuple((u-v) % 3 for u,v in zip(z7, z13))
    assert all((u+v) % 3 == 0 for u,v in zip(theta0, z_common))
    by_value = tuple(tuple(n for n,t in zip(arguments, theta0) if t == value) for value in range(3))
    assert by_value == ((3, 37628321721895030663, 3943, 2074391047,
                         5630017852243927175796978643, 459007058236632121),
                        (14851, 25339283101398432332395380583, 18307),
                        (427226465393228202177799, 3727, 13242230137))
    return examples, (common, generator, 1, by_value)


def check_conjugate_quotient_relations():
    """H97 in finite cyclic residue groups; the auxiliary rows are synthetic."""
    p, m = 3, 2
    full_order = p**m
    twist = (0, 1, 0)
    original = []
    for s, (q, r) in enumerate(((19, 13), (37, 31), (7, 73))):
        for w, sign in ((q, 1), (r, -1)):
            row = tuple(t+sign*(i == s) for i,t in enumerate(twist))
            original.append((w, row))
    first, second, third = (1, 2, 1), (2, 1, 1), (1, 1, 1)
    results = []
    for last_pair in (first, third):
        places = []
        for w, row in original:
            # Choose embeddings modulo the Frobenius subgroup in (Z/9)^*.
            embeddings = (1, 8, 2, 7, 4, 5) if w % 9 == 1 else (1, 8)
            places.extend((w, a, row) for a in embeddings)
        # The conjugate embeddings have the same exponents relative to their
        # respective images of zeta. Changing the *third pair* tests the need
        # to retain every place above the auxiliary rational prime.
        for a, row in zip((1, 8, 2, 7, 4, 5), (first, first, second, second, last_pair, last_pair)):
            places.append((127, a, row))
        residue_rows = []
        for w, a, row in places:
            k = valuation(w-1, p)
            order = p**k
            group_size = w**int(n_order(w, full_order))-1
            assert valuation(group_size, p) == m
            # Work in exponents of a generator of F_(w^f)^*: zeta maps to
            # g^(a*group_size/9). Add actual signs and arbitrary p^k-th powers.
            zeta_exponent = a*(group_size//full_order)
            raw = [zeta_exponent*b + (i % 2)*(group_size//2) + order*(w+i)
                   for i,b in enumerate(row)]
            extracted = tuple(v*pow(zeta_exponent, -1, order) % order for v in raw)
            assert extracted == tuple(b % order for b in row)
            residue_rows.append((order, extracted))
        # Equal rows give identical tests for every exponent vector.
        residue_rows = tuple(dict.fromkeys(residue_rows))
        moduli = tuple(order for order,_ in residue_rows)
        diagonal = {tuple(z % n for n in moduli) for z in range(full_order)}
        kernel, histogram = [], {}
        for e in product(range(full_order), repeat=3):
            values = tuple(sum(b*v for b,v in zip(row, e)) % order for order,row in residue_rows)
            actual = next(n for n in range(1, full_order+1)
                          if tuple(n*v % m0 for v,m0 in zip(values, moduli)) in diagonal)
            # Moduli are powers of p; the required order at a pair is the
            # smaller modulus divided by its gcd with the difference.
            pair_orders = [min(v,w)//gcd(min(v,w), values[i]-values[j])
                           for i,v in enumerate(moduli) for j,w in enumerate(moduli[:i])]
            assert actual == max(pair_orders)
            histogram[actual] = histogram.get(actual, 0)+1
            if actual == 1:
                assert all(v % p == 0 for v in e)
                kernel.append(e)
        results.append((kernel, histogram))
    assert results == [([(0,0,0), (3,3,6), (6,6,3)], {1: 3, 3: 78, 9: 648}),
                       ([(0,0,0)], {1: 1, 3: 26, 9: 702})]
    return results


def check_rational_norm_valuation_minor():
    """Two actual layers of the first H90 integer model, at p=3."""
    p = 3
    _, _, coords, factors_at_27 = two_prime_norm_models()[0]
    factors_at_9 = ((1899343,), (127, 1297, 88813), (37, 981280391851))
    norms, primes = [], []
    for m, factors_by_edge in ((1, factors_at_9), (2, factors_at_27)):
        for c, factors in zip(coords, factors_by_edge):
            a, b = Fraction(-c, sum(coords)-c).as_integer_ratio()
            u, v = a**(p**m), b**(p**m)
            layer = u*u+u*v+v*v
            assert valuation(layer, p) == 1
            norm = layer//p
            for ell in factors:
                certify_prime(ell)
            assert norm == prod(ell**valuation(norm, ell) for ell in factors)
            norms.append(norm)
            primes.append(factors[0])
    matrix = Matrix([[valuation(norm, ell) % p for norm in norms] for ell in primes])
    assert len(set(primes)) == 6 and matrix == Matrix.eye(6)
    return tuple(primes), int(matrix.det()) % p


def check_weighted_bottom_product(p, tables):
    """Test H103 from the separate residues of G0 and G1 at each embedding."""
    orbit, weighted = [], []
    for ell, entries in tables:
        by_label = {label: (g0, g1) for label,g0,g1 in entries}
        rows = []
        for z, (g0, g1) in by_label.items():
            log = {pow(z, b, ell): b for b in range(p)}
            powers = [1, 1]
            conjugates = []
            for a in range(1, p):
                zero, one = by_label[pow(z, a, ell)]
                conjugates.append(log[zero*pow(one, -1, ell) % ell])
                for j,value in enumerate((zero, one)):
                    powers[j] = powers[j]*pow(value, pow(a, -1, p), ell) % ell
            lg0, lg1 = powers
            lh = lg0*pow(lg1, -1, ell) % ell
            assert lg0*pow(z, -1, ell) % ell == 1       # Lc0=0 with the indicated twist.
            assert lh*pow(g1*z, -1, ell) % ell == 1     # Ld=Y1 with the same twist.
            assert lg1*g1 % ell == 1                   # LY1=-Y1.
            assert all((conjugates[a-1]+conjugates[p-a-1]) % p == 0 for a in range(1,p))
            rows.append((log[lh], log[lg1], log[lg0]))
            orbit.append(conjugates[:(p-1)//2])
        weighted.append((ell, tuple(rows)))
    # Quotient by the one common twist across *both* rational primes.
    relations = []
    for e in product(range(p), repeat=(p-1)//2):
        readings = {sum(x*y for x,y in zip(row, e)) % p for row in orbit}
        if len(readings) == 1:
            relations.append(e)
    assert relations == [(0,)*((p-1)//2)]
    assert orbit == [[1,0], [0,2], [0,2], [1,0]] + [[0,0]]*4
    assert weighted == [(13451, ((2,4,1),)*4), (31, ((0,1,1),)*4)]
    return weighted, tuple(zip(*orbit))


def check_bottom_layer_exceptional_readings(*, weighted_reports=None):
    """Evaluate the quotient of the linear and Fermat-power readings at every label."""
    p, q, r = 5, 13451, 31

    def lift_root(root, target, ell, precision):
        # Lift root^p=target one digit at a time, including the cyclotomic labels.
        modulus = ell
        assert (root**p-target) % ell == 0
        inverse_derivative = pow(p*root**(p-1), -1, ell)
        for _ in range(1, precision):
            root += modulus*(-((root**p-target)//modulus)*inverse_derivative % ell)
            modulus *= ell
        assert (root**p-target) % modulus == 0
        return root

    results = []
    for e in (1, 2):
        a, precision = (q*r)**e, p*e+3
        charts = []
        for ell, generator in ((q, 2), (r, 3)):
            certify_prime(ell)
            assert n_order(generator, ell) == ell-1 and pow(p, (ell-1)//p, ell) == 1
            omega = pow(generator, (ell-1)//p, ell)
            xi = omega if ell == q else 1
            modulus = ell**precision
            b = lift_root(-xi % ell, -1-a**p, ell, precision)
            lifted_xi = lift_root(xi, 1, ell, precision)
            assert valuation((b+lifted_xi) % modulus, ell) == p*e
            charts.append((ell, omega, xi, b, modulus))
        # The same primitive integer coordinates (a,b,1) realize both charts to
        # the stated precision. The Fermat equation is tested locally.
        b = int(crt([c[4] for c in charts], [c[3] for c in charts])[0])
        coords = (a, b, 1)
        assert gcd(a, b) == 1
        lines = tuple(sum(coords)-x for x in coords)
        place_rows, actual_products = [], []
        for ell, omega, xi, _, modulus in charts:
            assert sum(pow(x, p, modulus) for x in coords) % modulus == 0
            assert valuation(lines[0], ell) == (0 if ell == q else p*e)
            for marks in ((1,1,1), (p,1,1), (1,p,1), (1,1,p)):
                for side, mark in zip(lines, marks):
                    height = valuation(side, ell)
                    unit = mark*(side//ell**height) % ell
                    assert height % p == 0 and pow(unit, (ell-1)//p, ell) == 1
            readings, products = [], []
            # The six H105 factors contribute coordinate primes only through
            # R_j R_k in the Phi_5 term before they are removed.
            for i, (x, side) in enumerate(zip(coords, lines)):
                common = gcd(x, side)
                a0, b0 = -x//common, side//common
                assert gcd(a0, b0) == 1
                for power in (1, p):
                    u, v = pow(a0, power, modulus), pow(b0, power, modulus)
                    phi = sum(pow(u, j, modulus)*pow(v, p-1-j, modulus) for j in range(p)) % modulus
                    assert valuation(phi, ell) == (e if ell == q and i != 0 and power == 1 else 0)
            for j in range(1, p):
                label = pow(omega, j, ell)
                z = lift_root(label, 1, ell, precision)
                orders, residue = [], 1
                separate, total_orders = [1, 1], [0, 0]
                for x, side in zip(coords, lines):
                    # Homogenize Y_{-x/side}(z)/Y_{(-x/side)^p}(z).
                    # Strip valuations before division, including at the pole of -x/side.
                    xp, sp = pow(x, p, modulus), pow(side, p, modulus)
                    factors = [(z*side+x) % modulus, (sp+z*xp) % modulus,
                               (side+z*x) % modulus, (z*sp+xp) % modulus]
                    assert all(factors)
                    valuations = [valuation(v, ell) for v in factors]
                    units = [(v//ell**w) % ell**e for v,w in zip(factors, valuations)]
                    orders.append(sum(valuations[:2])-sum(valuations[2:]))
                    residue = residue*units[0]*units[1]*pow(units[2]*units[3], -1, ell) % ell
                    for idx, (num, den) in enumerate(((0, 2), (3, 1))):
                        separate[idx] = separate[idx]*units[num]*pow(units[den], -1, ell**e) % ell**e
                        total_orders[idx] += valuations[num]-valuations[den]
                expected_orders = [0, 0, 0]
                if ell == q and label == xi:
                    expected_orders = [0, e, -e]
                if ell == q and label == pow(xi, -1, ell):
                    expected_orders = [0, -e, e]
                assert orders == expected_orders
                assert residue == (label if any(orders) else 1)
                assert total_orders == [0, 0]
                exponent = 1 if ell == q else -1
                assert separate[1] == pow(z, exponent, ell**e)
                assert separate[0] == pow(z, exponent+int(any(orders)), ell**e)
                products.append((label, separate[0] % ell, separate[1] % ell))
                # H106: the unpowered exceptional pair moves when the input is raised to n.
                power_products = {}
                for n in range(1, p + 1):
                    unit_part, total_order = 1, 0
                    for coord, side in zip(coords, lines):
                        numerator_x = pow(-coord, n, modulus)
                        denominator_x = pow(side, n, modulus)
                        numerator = (z * denominator_x - numerator_x) % modulus
                        denominator = (denominator_x - z * numerator_x) % modulus
                        assert numerator and denominator
                        num_order = valuation(numerator, ell)
                        den_order = valuation(denominator, ell)
                        total_order += num_order - den_order
                        unit_part *= (numerator // ell**num_order) * pow(denominator // ell**den_order, -1, ell**e)
                        unit_part %= ell**e
                    reading = 1 if ell == q else -1
                    if n < p and ell == q and label in (pow(xi, n, ell), pow(xi, -n, ell)):
                        reading += pow(n, -1, p)
                    assert total_order == 0 and unit_part == pow(z, reading, ell**e)
                    power_products[n] = unit_part
                for n in range(1, p):
                    assert (power_products[n] * power_products[p-n] - power_products[p]**2) % ell**e == 0
                if ell == q:
                    # All five conjugates in the first transfer lie in F_q.
                    # At depth 25 their edge factors are units, even at an exceptional label.
                    eta = pow(2, (q-1)//(p*p), q)
                    lifts = [pow(eta, j+p*t, q) for t in range(p)]
                    assert len(set(lifts)) == p and all(pow(v, p, q) == label for v in lifts)
                    for x, side in zip(coords, lines):
                        transferred = prod((v*side+x)*pow(side+v*x, -1, q) for v in lifts) % q
                        xp, sp = pow(x, p, q), pow(side, p, q)
                        assert transferred == (label*sp+xp)*pow(sp+label*xp, -1, q) % q
                    # At a prime with v_5(q-1)=2 the exceptional unit is a
                    # fifth power, and its class modulo 25th powers has order five.
                    assert valuation(q-1, p) == 2 and pow(residue, (q-1)//p, q) == 1
                    assert n_order(pow(residue, (q-1)//(p*p), q), q) == (p if any(orders) else 1)
                readings.append((label, tuple(orders), residue))
            place_rows.append((ell, readings))
            actual_products.append((ell, products))
        weighted = check_weighted_bottom_product(p, actual_products)
        if weighted_reports is not None:
            weighted_reports.append((e, weighted))
        results.append((e, place_rows))
    return results


def check_transfer_and_six_residue_lattice():
    """H100-H101 for finite mixed-depth lattices, and actual generator norms."""
    p = 3
    output = []
    for pairs in (((19,13), (37,31), (7,73)), ((19,13), (37,31), (7,43))):
        sides = [(v, i, sign) for i,(q,r) in enumerate(pairs) for v,sign in ((q,1),(r,-1))]
        depths = [valuation(v-1,p) for v,_,_ in sides]
        d = max(depths)
        common = min(max(depths[::2]), max(depths[1::2]))
        vectors = tuple(product(range(p**d), repeat=3))
        kernels, sizes, orders = {}, [], []
        for t in (1, 2, 3):
            cyclic = [v**int(n_order(v,p**t))-1 for v,_,_ in sides]
            assert all(valuation(size,p) == max(t,k) for size,k in zip(cyclic,depths))
            residues = tuple(p**k for k in depths)
            root = tuple(size//p**t for size in cyclic)
            diagonal = {tuple(z*g % mod for g,mod in zip(root,residues)) for z in range(p**t)}
            kernel = set()
            for e in vectors:
                # Choose J=(0,1,0) for the actual residue quotient calculation.
                actual = tuple(g*(e[1]+sign*e[i]) % mod
                               for g,mod,(_,i,sign) in zip(root,residues,sides))
                prescribed = [sign*e[i] for _,i,sign in sides]
                compatible = all((a-b) % p**min(t,k,l) == 0 for a,k in zip(prescribed,depths)
                                 for b,l in zip(prescribed,depths))
                assert (actual in diagonal) == compatible
                if compatible:
                    kernel.add(e)
            order = next(n for n in range(1,p**d+1) if (n % p**d,)*3 in kernel)
            assert order == p**min(t,common)
            kernels[t] = kernel
            for s in range(1, t+1):
                assert kernel <= kernels[s]
                assert all(tuple(p**(t-s)*x % p**d for x in e) in kernel for e in kernels[s])
                for size,(v,_,_) in zip(cyclic,sides):
                    lower_size = v**int(n_order(v,p**s))-1
                    # Extend the residue field and compare the two zeta powers.
                    assert size//lower_size * (lower_size//p**s) == p**(t-s)*(size//p**t)
            sizes.append(len(kernel))
            orders.append(order)
            assert ((p**(t-1) % p**d,)*3 in kernel) == (t > common)
        output.append((common, tuple(sizes), tuple(orders)))

    # At 163 all 81st roots split. Multiply every conjugate of the H100
    # numerator and denominator and compare to the norm at the lower layer.
    prime, generator, count = 163, int(primitive_root(163)), 0
    for t in (1,2,3,4):
        zt = pow(generator, (prime-1)//p**t, prime)
        for s in range(1,t+1):
            zs, degree = pow(zt,p**(t-s),prime), p**(t-s)
            lifts = [pow(zt, 1+k*p**s, prime) for k in range(degree)]
            assert len(set(lifts)) == degree and all(pow(v,degree,prime) == zs for v in lifts)
            for j, mark in product((1,2), (0,1)):
                a,b = pow(generator,p**j,prime), 1
                actual = prod((a-v*b)*pow(1-v, -(1-mark), prime) for v in lifts) % prime
                expected = ((pow(a,degree,prime)-zs*pow(b,degree,prime)) *
                            pow(1-zs, -(1-mark), prime)) % prime
                assert actual == expected != 0
                count += 1
    return output, count


def check_bottom_fermat_polynomial():
    """Exact H105 polynomial identity, including its error off the Fermat curve."""
    x,y,z = symbols("x y z")
    a,b,c = (Poly(v,x,y,z,domain="ZZ") for v in (x,y,z))
    total = a+b+c
    checks = []
    for p in (5,7,11,37):
        values = []
        fermat = a**p+b**p+c**p
        for i,j,k in ((a,b,c), (b,c,a), (c,a,b)):
            side = j+k
            wp = (side**p-j**p-k**p).exquo(p*j*k*side)
            phi = sum((-i)**h*side**(p-1-h) for h in range(p))
            assert total*phi-p*j*k*side*wp == fermat
            values.append(wp)
        assert all((w-values[0]).rem(total).is_zero for w in values[1:])
        checks.append((p, values[0].total_degree()))
    return checks


def jacobi_coefficients(p, ell):
    """Coefficients of J(chi^(-s),chi^(-1)) in powers of the chosen zeta."""
    generator = int(primitive_root(ell))
    exponents = [0] * ell
    value = 1
    for j in range(ell - 1):
        exponents[value] = j % p
        value = value * generator % ell
    coefficients = []
    for s in range(1, p - 1):
        counts = [0] * p
        for x in range(2, ell):
            counts[(-s * exponents[x] - exponents[1-x]) % p] += 1
        coefficients.append(counts)
    return pow(generator, (ell-1)//p, ell), coefficients


def jacobi_quotient_at(coefficients, root, prime):
    def evaluate(z):
        return prod(sum(n * pow(z, j, prime) for j, n in enumerate(row))
                    for row in coefficients) % prime

    return evaluate(root) * pow(evaluate(pow(root, -1, prime)), -1, prime) % prime


def check_jacobi_readings_at_all_residue_degrees():
    """Compare the Jacobi product at every marking with the Dirichlet character at its source."""
    p, sources = 5, (101, 151, 251)
    z = symbols("z")
    primes = (3, 7, 11, 17, 19, 149, 401)
    digits = {r: [] for r in primes}
    slopes = {}
    for r in primes:
        f = int(n_order(r, p))
        k = (r**f - 1) // p
        slopes[r] = k * pow(f, -1, p) % p
        assert slopes[r] == ((r**(p-1)-1)//p) * pow(p-1, -1, p) % p
        modulus = Poly(cyclotomic_poly(p, z), z, modulus=r)
        one = Poly(1, z, modulus=r)

        def power(value, exponent):
            result = one
            while exponent:
                if exponent % 2:
                    result = (result * value).rem(modulus)
                value = (value * value).rem(modulus)
                exponent //= 2
            return result

        for q in sources:
            root_q, rows = jacobi_coefficients(p, q)
            direction = next(i for i in range(p) if pow(root_q, i, q) == pow(r, (q-1)//p, q))
            numerator = denominator = one
            for row in rows:
                direct = sum(count * z**i for i, count in enumerate(row))
                conjugate = sum(count * z**((-i) % p) for i, count in enumerate(row))
                numerator = (numerator * Poly(direct, z, modulus=r)).rem(modulus)
                denominator = (denominator * Poly(conjugate, z, modulus=r)).rem(modulus)
            ratio = (numerator * denominator.invert(modulus)).rem(modulus)
            expected = Poly(z**(2*f*direction % p), z, modulus=r).rem(modulus)
            assert power(ratio, k) == expected
            digits[r].append(direction)

    # The two shallow primes have opposite cyclotomic digits. The third prime is deep.
    divisor = {3: 1, 17: 1, 7: -1}
    assert slopes[3] and slopes[17] and not slopes[7]
    assert sum(mult * slopes[r] for r, mult in divisor.items()) % p == 0
    product_readings = []
    for i, q in enumerate(sources):
        root_q = pow(int(primitive_root(q)), (q-1)//p, q)
        expected = pow(3 * 17 * pow(7, -1, q) % q, (q-1)//p, q)
        digit = sum(mult * digits[r][i] for r, mult in divisor.items()) % p
        assert pow(root_q, digit, q) == expected
        for twist in range(p):
            assert sum(mult * (digits[r][i] + twist * slopes[r]) for r, mult in divisor.items()) % p == digit
        product_readings.append(digit)
    assert any(product_readings)
    return [(r, int(n_order(r, p)), slopes[r]) for r in primes], product_readings


def jacobi_source_row(p, q, coefficients):
    k = valuation(q - 1, p)
    modulus = p**k
    generator = int(primitive_root(q))
    z = pow(generator, (q-1)//p, q)
    scale = pow((q-1)//modulus, -1, modulus)
    logs = {pow(generator, j, q): j * scale % modulus for j in range(q-1)}
    readings = [jacobi_quotient_at(coefficients, pow(z, a, q), q) for a in range(1, p)]
    projected = sum(logs[value] * pow(a, -p**(k-1), modulus)
                    for a, value in enumerate(readings, 1))
    return projected * pow(p-1, -1, modulus) % modulus


def check_bottom_jacobi_rows():
    # These rational inputs match the original unit, zero and wild readings.
    # They are not claimed to form a global Fermat point.
    p, sources = 3, (7, 13, 19)
    source_forms = ((3, 1), (4, 1), (5, 2))
    jacobi_cache = {}
    reports = []
    for wild_index in (None, 2):
        inputs = [(217, 94), (13, 10), (76, 241) if wild_index is None else (19, 132)]
        rows = [[0] * len(inputs) for q in sources]
        reverse = [[0] * len(inputs) for q in sources]
        for i, (a, b) in enumerate(inputs):
            wild = int(i == wild_index)
            norm = (a**6+a**3*b**3+b**6) // p**(1-wild)
            for ell, multiplicity in factorint(norm).items():
                assert (ell-1) % p**2 == 0
                if ell not in jacobi_cache:
                    jacobi_cache[ell] = jacobi_coefficients(p, ell)
                gamma, coefficients = jacobi_cache[ell]
                mark = pow(a * pow(b, -1, ell), p, ell)
                d = next(j for j in range(1, p) if pow(gamma, j, ell) == mark)
                for s, (q, (u, v)) in enumerate(zip(sources, source_forms)):
                    k = valuation(q-1, p)
                    forward = jacobi_source_row(p, q, coefficients)
                    rows[s][i] += multiplicity * pow(d, -p**(k-1), p**k) * forward
                    gen_q = int(primitive_root(q))
                    root_q = pow(gen_q, (q-1)//p, q)
                    mark_q = -u * pow(v, -1, q) % q
                    d_q = next(j for j in range(1, p) if pow(root_q, j, q) == mark_q)
                    chi_ell_at_q = next(j for j in range(p) if pow(root_q, j, q) == pow(ell, (q-1)//p, q))
                    reverse_digit = 2 * pow(d_q, -1, p) * chi_ell_at_q % p
                    # The cubic source factor is (u+v*zeta)^3 of norm q^3.
                    theta_value = 1
                    for j in range(1, p):
                        z = pow(gamma, pow(j, -1, p), ell)
                        ratio = (u+v*z) * pow(u+v*pow(z, -1, ell), -1, ell) % ell
                        theta_value = theta_value * pow(ratio, p*j, ell) % ell
                    assert pow(theta_value, (ell-1)//p**2, ell) == pow(gamma, reverse_digit, ell)
                    reverse[s][i] += multiplicity * reverse_digit
        for s, (q, (u, v)) in enumerate(zip(sources, source_forms)):
            k = valuation(q-1, p)
            root_q = pow(int(primitive_root(q)), (q-1)//p, q)
            d_q = next(j for j in range(1, p) if pow(root_q, j, q) == -u * pow(v, -1, q) % q)
            p_digit = next(j for j in range(p) if pow(root_q, j, q) == pow(p, (q-1)//p, q))
            # For C=(u+v*zeta_3)^3 the quotient in (H111) is
            # its zeta coefficient divided by 9*C, since pi^2=-3*zeta.
            coeff = 3*u*v*(u-v)
            assert coeff % 9 == 0
            wild_digit = (coeff//9) * pow((u+v)**3, -1, p) % p
            assert (wild_digit + 2*pow(d_q, -1, p)*p_digit) % p == 0
            for i in range(3):
                rows[s][i] %= p**k
                reverse[s][i] %= p
                expected = -(int(s == i) + int(i == wild_index)) * p**(k-1)
                assert rows[s][i] == expected % p**k
                assert reverse[s][i] == (int(i == wild_index)-int(s == i))*2*pow(d_q, -1, p)*p_digit % p
        reports.append((rows, reverse))
    return reports


def check_jacobi_product_in_cyclotomic_field():
    z = symbols("z")
    # The last input has a generic wild residue, normalized by zeta^(-2).
    for p, a, b, sign, twist in ((3, 11, 6, 1, 1), (3, 31, 34, -1, 0), (5, 2, 1, 1, -2)):
        modulus = Poly(cyclotomic_poly(p, z), z)
        one = Poly(1, z)
        def root(j):
            return Poly(z**(j % p), z)
        left_num = left_den = right_num = right_den = one
        for j in range(1, p):
            inv = pow(j, -1, p)
            numerator = sign*root(inv*twist)*(b**p*root(inv)-a**p)
            denominator = b**p-a**p*root(inv)
            left_num = (left_num*numerator**j).rem(modulus)
            left_den = (left_den*denominator**j).rem(modulus)
        norm = sum(a**(p*j)*b**(p*(p-1-j)) for j in range(p))
        tame = norm // (p if (a-b) % p == 0 else 1)
        for ell, multiplicity in factorint(tame).items():
            gamma, coefficients = jacobi_coefficients(p, ell)
            mark = pow(a*pow(b, -1, ell), p, ell)
            d = next(j for j in range(1, p) if pow(gamma, j, ell) == mark)
            inv = pow(d, -1, p)
            for row in coefficients:
                numerator = sum(n*root(inv*j) for j,n in enumerate(row))
                denominator = sum(n*root(-inv*j) for j,n in enumerate(row))
                right_num = (right_num*numerator**multiplicity).rem(modulus)
                right_den = (right_den*denominator**multiplicity).rem(modulus)
        assert not (left_num*right_den-left_den*right_num).rem(modulus)
        field_element = (left_num * left_den.invert(modulus)).rem(modulus)
        projected = Rational(field_element.nth(1))
        assert projected.q == tame**(p-2)
    return "three exact identities and reduced trace denominators, including multiplicities two and three"


def check_higher_jacobi_digit_at_local_fermat_point():
    p, q, ell = 5, 101, 60601
    gamma, coefficients = jacobi_coefficients(p, ell)
    assert ell % q == 1 and pow(q, (ell-1)//p, ell) == 1
    digit = jacobi_source_row(p, q, coefficients)
    assert digit == 10
    coords = (11781, 48821, 34668)
    sides = [(sum(coords)-a) % ell for a in coords]
    assert sum(a**p for a in coords) % ell == 0 and sides == [22888, 46449, 1]
    assert all(pow(mark*s, (ell-1)//p, ell) == 1 for s,mark in zip(sides, (1,5,1)))
    ratios = [-a*pow(side,-1,ell) % ell for a,side in zip(coords,sides)]
    assert [n_order(x, ell) for x in ratios] == [30300, 60600, 25]
    assert ratios[2] == 25933 and pow(ratios[2], p, ell) == gamma
    assert p*(coords[0]**(p-1)-coords[1]**(p-1)) % ell == 50580
    return p, q, ell, gamma, digit


def check_cross_edge_coordinate_recovery():
    p = 5
    support = [(101, 1), (151, 2)]
    cofactor = prod(q**e for q, e in support)
    numerator, denominator = -7 * cofactor, 11
    moduli, residues, readings = [], [], []

    def derivative(z, exponent, modulus):
        total = 0
        for a in range(1, p):
            root = pow(z, pow(a, -1, p), modulus)
            total += a * (1 + root) * pow(1 - root, -1, modulus)
        return -exponent * total % modulus

    def minus_y_product(y, z, modulus):
        value = 1
        for a in range(1, p):
            root = pow(z, pow(a, -1, p), modulus)
            factor = (y - root) * pow(1 - root * y, -1, modulus) % modulus
            value = value * pow(factor, a, modulus) % modulus
        return value

    def external_value(u, z, exponent, modulus):
        y = pow(1 + pow(u, p, modulus), exponent // p, modulus)
        y = y * pow(1 + u, -exponent, modulus) % modulus
        return minus_y_product(y, z, modulus)

    for q, e in support:
        step = q**e
        modulus = step**3
        depth = p * e + 1
        deep_modulus = q**depth
        generator = int(primitive_root(q))
        root = pow(generator, (q - 1) // p * q**(depth - 1), deep_modulus)
        u = numerator * pow(denominator, -1, deep_modulus) % deep_modulus
        original_mark = pow(root, 2, deep_modulus)
        # r^p=1+u^p and r=original_mark modulo q.
        r = original_mark
        for _ in range(depth.bit_length()):
            r = (r - (r**p - (1 + u**p)) * pow(p * r**(p-1), -1, deep_modulus)) % deep_modulus
        assert (r**p - 1 - u**p) % deep_modulus == 0
        assert (r - original_mark) % (step**p) == 0 and r != original_mark
        opposite_u = -u * pow(r, -1, deep_modulus) % deep_modulus
        coords = (u, -r, 1)
        sides = [sum(coords) - a for a in coords]
        powers = [-pow(a, p, deep_modulus) * pow(side, -1, deep_modulus) % deep_modulus
                  for a, side in zip(coords, sides)]
        tau = powers[1] * pow(powers[2], -1, deep_modulus) % deep_modulus
        assert tau % q == original_mark % q
        predicted = (original_mark - tau) * pow(1 + tau, -1, step**p) % (step**p)
        assert predicted == u % (step**p)
        trace = 0
        own_values, recovered_digits = [], []
        for d in range(1, p):
            z = pow(root, d, deep_modulus)
            direct = []
            for a, side in zip(coords, sides):
                x = -a * pow(side, -1, deep_modulus) % deep_modulus
                direct.append(minus_y_product(pow(x, p, deep_modulus), z, deep_modulus))
            assert direct[1] % (step**p) == external_value(predicted, z, p, step**p)
            assert direct[2] % (step**p) == external_value(-predicted*pow(original_mark, -1, step**p), z, p, step**p)
            trace_term = sum(P * (sum(powers) - P)**2 * (W - pow(W, -1, modulus))
                             for P, W in zip(powers, direct))
            trace += (pow(z, -1, modulus) - z) * trace_term
            own = 1
            y = pow(u, p, deep_modulus)
            for a in range(1, p):
                za = pow(z, pow(a, -1, p), deep_modulus)
                factor = (1 - pow(za, -1, deep_modulus)*y) * pow(1 - za*y, -1, deep_modulus)
                own = own * pow(factor, a, deep_modulus) % deep_modulus
            own_values.append((own-1) % deep_modulus)
            A = derivative(z, p, modulus)
            if A % q == 0:
                continue
            X = (external_value(u, z, p, modulus) - 1) % modulus
            tight = q * step
            Y = (external_value(opposite_u, z, p**2, tight) - 1) % tight
            assert X % step == Y % step == 0 and (X//step) % q and (Y//step) % q
            rho = -(X//step) * p * pow(Y//step, -1, q) % q
            # N_k/N_j=p.  Both are rational units in these residue fields.
            assert rho == original_mark % q
            double_difference = (external_value(step, z, p, modulus)
                                 + external_value(-step, z, p, modulus) - 2) % modulus
            assert double_difference % (step**2) == 0
            B = double_difference // (step**2) * pow(2, -1, step) % step
            inv_A = pow(A, -1, modulus)
            recovered = (inv_A * X - B * inv_A**3 * X**2) % modulus
            assert recovered == u % modulus
            recovered_digits.append((rho, recovered))
        assert any(own_values) and all(value % (step**p) == 0 for value in own_values)
        trace = trace * pow(p, -1, modulus) % modulus
        def trace_on_layer(exponent):
            total = 0
            for mark in range(1,p):
                z = pow(root,mark,deep_modulus)
                for a,side,P in zip(coords,sides,powers):
                    x = -a*pow(side,-1,deep_modulus) % deep_modulus
                    W = minus_y_product(pow(x,exponent,deep_modulus),z,deep_modulus)
                    total += (pow(z,-1,deep_modulus)-z)*P*(sum(powers)-P)**2*(W-pow(W,-1,deep_modulus))
            return total*pow(p,-1,deep_modulus) % deep_modulus

        layers = [trace_on_layer(p**k) for k in (1,2,3)]
        assert layers[0] % modulus == trace
        assert (layers[1]-p*layers[0]) % step**3 == 0
        assert (layers[2]-(p+p**3)*layers[1]+p**4*layers[0]) % step**5 == 0

        c = p * (p-1) * (p-2) // 3
        leading = c*powers[1]*powers[2]**2*(1+pow(original_mark, -1, modulus))*u**2
        assert trace == leading % modulus and valuation(trace, q) == 2*e
        for wild in (None, 0, 1, 2):
            values = []
            for i, (a, side) in enumerate(zip(coords, sides)):
                homogeneous = sum(pow(-a, p*j, q) * pow(side, p*(p-1-j), q)
                                  for j in range(p))
                values.append(homogeneous * pow(p, int(i == wild)-1, q) % q)
            common_denominator = pow(prod(values), p-2, q)
            integer_unit = trace//step**2 * common_denominator * pow(2, -1, q)
            prescribed = 2*c*p**int(wild is None) * (powers[1]+powers[2])
            assert pow(integer_unit, (q-1)//2, q) == pow(prescribed, (q-1)//2, q)
        assert len(set(recovered_digits)) == 1
        rho, residue = recovered_digits[0]
        moduli.append(modulus)
        residues.append(residue)
        readings.append((q, e, rho, len(recovered_digits), trace//step**2))

    height = int(integer_nthroot(2*p*cofactor**p, p-1)[0])
    combined = int(crt(moduli, residues)[0])
    assert 2 * (height + 1)**2 < cofactor**3
    r0, r1 = cofactor**3, combined
    t0, t1 = 0, 1
    while r1 > height:
        quotient, remainder = divmod(r0, r1)
        r0, r1 = r1, remainder
        t0, t1 = t1, t0 - quotient*t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    assert (r1, t1) == (numerator, denominator)
    return readings, (r1, t1)


def check_trace_at_two_and_p():
    z = symbols("z")

    def row(p, coords):
        modulus = Poly(cyclotomic_poly(p, z), z)
        sides = [sum(coords)-a for a in coords]
        powers = [sum((-coords[(i+1)%3])**j * coords[(i+2)%3]**(p-1-j) for j in range(p))
                  for i in range(3)]
        normalized = []
        for a, side in zip(coords, sides):
            x = Fraction(-a, side)
            num, den = Poly(1,z), Poly(1,z)
            for k in range(1,p):
                root = Poly(z**pow(k,-1,p),z)
                num = (num*(x.numerator**p - x.denominator**p*root)**k).rem(modulus)
                den = (den*(x.denominator**p - x.numerator**p*root)**k).rem(modulus)
            normalized.append((num*den.invert(modulus)).rem(modulus).nth(1))
        return sum(P*((sum(powers)-P)/Rational(2))**2 * coefficient
                   for P, coefficient in zip(powers, normalized))

    def residue(number, modulus):
        n, d = Fraction(number).as_integer_ratio()
        return n * pow(d, -1, modulus) % modulus

    for p, h in ((5,1), (5,2), (7,1)):
        a = 2**h
        coords = (a, -1-a**p, 1)
        projected = residue(row(p, coords), 4)
        for wild in (None, 0, 1, 2):
            common_denominator = 1
            for i, coordinate in enumerate(coords):
                x = Fraction(-coordinate, sum(coords)-coordinate)
                cyclotomic = sum(pow(x.numerator, p*j, 4)*pow(x.denominator, p*(p-1-j), 4)
                                 for j in range(p))
                common_denominator *= pow(cyclotomic*pow(p, int(i == wild)-1, 4), p-2, 4)
            assert projected * common_denominator % 4 == pow(p, int(wild is None), 4)
    reports = []
    for p, coords in [(5, (1, 1, 3)), (7, (1, 2, 4))]:
        predicted = -(p-1)*(p-2)//3 * sum(pow(a, -1, p) for a in coords) % p
        actual = residue(row(p, coords)/(p*sum(coords)), p)
        assert actual == predicted
        reports.append((p, "I", actual))
    for p in (5, 7):
        a = p**3
        actual = residue(row(p, (a, -1-a**p//p, 1))/p, p)
        assert actual == (-1)**((p-1)//2) % p
        reports.append((p, "II", actual))
    for p, r, e, b in ((5,3,1,2), (5,7,2,1), (7,3,1,1)):
        a = r**e
        precision = r**e
        c = -pow(p*b**(p-1),-1,precision) % precision or precision
        coords = (a, -b+c*a**p, b)
        assert sum(v**p for v in coords) % (a**p*precision) == 0
        assert residue(row(p,coords),precision) == ((-1)**((p-1)//2)*p*b**(3*(p-1))) % precision
        reports.append((p, "linear root", r, e))
    return reports


def quadratic_arithmetic(modulus, delta):

    def multiply(x, y):
        a, b = x
        c, d = y
        return ((a*c + delta*b*d) % modulus, (a*d + b*c) % modulus)

    def inverse(x):
        a, b = x
        norm_inverse = pow(a*a-delta*b*b, -1, modulus)
        return (a*norm_inverse % modulus, -b*norm_inverse % modulus)

    def power(x, exponent):
        value = (1, 0)
        while exponent:
            if exponent % 2:
                value = multiply(value, x)
            x = multiply(x, x)
            exponent //= 2
        return value

    return multiply, inverse, power


def quadratic_fibre_trace(p, q, delta, residue_root, precision=2):
    modulus = q**precision
    multiply, inverse, power = quadratic_arithmetic(modulus, delta)
    zeta = power(residue_root, q**(2*(precision//2)))
    assert pow(delta, (q-1)//2, q) == q-1 and power(zeta, p) == (1,0)
    assert tuple(entry % q for entry in zeta) == residue_root and residue_root != (1,0)
    roots = [power(zeta, a) for a in range(p)]

    def project(y):
        factors = [(1,0)]
        for a, b in roots[1:]:
            factors.append(multiply((y-a, -b), inverse((1-y*a, -y*b))))
        real, imaginary = 0, 0
        for t in range(1, p):
            term = (1,0)
            for a in range(1,p):
                term = multiply(term, power(factors[t*pow(a,-1,p) % p], a))
            coefficient = (roots[-t][0]-roots[t][0], roots[-t][1]-roots[t][1])
            part = multiply(coefficient, term)
            real += part[0]
            imaginary += part[1]
        assert imaginary % modulus == 0
        return real * pow(p, -1, modulus) % modulus

    def trace_at(point, exponent):
        assert sum(pow(a, p, modulus) for a in point) % modulus == 0
        side_inverses = [pow(sum(point)-a, -1, modulus) for a in point]
        powers = [-pow(a, p, modulus)*inv % modulus for a, inv in zip(point, side_inverses)]
        projections = [project(pow(-a*inv, exponent, modulus)) for a, inv in zip(point, side_inverses)]
        trace = 2*sum(P*(sum(powers)-P)**2*h for P,h in zip(powers,projections)) % modulus
        return projections, trace

    return trace_at


def check_nonsplit_prime_of_the_trace_numerator():
    p, q = 37, 73
    modulus = q*q
    trace_at = quadratic_fibre_trace(p,q,5,(22,3))
    coords = (1, 6, 445)
    moved = (1, 6+q, 518)
    projections, trace = trace_at(coords, p)
    assert projections == [4745,5183,365] and trace == 20*q
    _, moved_trace = trace_at(moved, p)
    assert moved_trace == 9*q and (moved_trace-trace)//q % q == 62
    assert [trace_at(point, p**2)[1] for point in (coords,moved)] == [24*q,53*q]
    assert (20-11*35) % q == 0 and (24+29*35) % q == 17
    inverse_exponent = pow(p, -1, q*(q-1))
    sides = [sum(coords)-a for a in coords]
    for wild in (None,0,1,2):
        cofactor = 1
        for i, (a, side) in enumerate(zip(coords,sides)):
            target = p**int(i == wild)*side % modulus
            t = pow(target, inverse_exponent, modulus)
            assert pow(t,p,modulus) == target
            cofactor = -a*pow(t,-1,modulus)*cofactor % modulus
        assert pow(cofactor,(q-1)//2,q) == q-1
    return coords, projections, trace, q, (moved_trace-trace)//q


def check_reciprocity_sign_for_trace():
    def symbol(a, q):
        digit = pow(a, (q-1)//2, q)
        return -1 if digit == q-1 else digit

    p = 7
    primes = [q for q in range(1+p*p, 5000, p*p) if isprime(q)]
    sources = (next(q for q in primes if q % 4 == 3),
               *(q for q in primes if q % 4 == 1))[:3]
    V = prod(sources)
    assert V % 4 == 3
    for wild in (None, 1):
        P = [p**int(i == wild)*q**p for i,q in enumerate(sources)]
        c = p*(p-1)*(p-2)//3
        given = [2*c*(sum(P)-v) for v in P]
        for sign in (1,-1):
            for size in range(1,2000,2):
                x = sign*size*p**int(wild is not None)
                if x % 4 != p**int(wild is None) % 4 or gcd(size,p*V) != 1:
                    continue
                if all(symbol(x,q) == symbol(g*p**int(wild is None),q) != 0
                       for g,q in zip(given,sources)):
                    break
            else:
                raise AssertionError("No signed residue representative")
            left = prod(symbol(V,r) for r,e in factorint(size).items() if e % 2)
            assert left == prod(symbol(g,q) for g,q in zip(given,sources))
    return sources, V % 4


def check_quadratic_characters_on_marked_values():
    """Test the two Hilbert products on factored binary inputs, without assuming a Fermat point."""
    def verify(p, factors, mark, sign_power):
        for d in range(1, p):
            sign = 1
            for q, e in factors.items():
                z = mark(q)
                assert z != 1 and pow(z, p, q) == 1
                value = (1-pow(z, d, q))*pow(1-z, -1, q) % q
                sign *= (-1 if pow(value, (q-1)//2, q) == q-1 else 1)**e
                assert value != 0
            assert sign == (-1 if pow(d, (p-1)//2, p) == p-1 else 1)**sign_power

    counts = [0, 0]
    for p in (5, 7, 11):
        for a, b in ((1,3), (1,7), (3,5), (4,1), (4,3), (8,3), (11,9), (-1,5)):
            if gcd(a,b) != 1 or a+b == 0:
                continue
            wild = int((a+b) % p == 0)
            norm = (a**p+b**p)//(a+b)//p**wild
            verify(p, factorint(norm), lambda q: -a*pow(b,-1,q) % q,
                   int(a % 2 == b % 2) + wild)
            counts[0] += 1
    for p, a, b in ((3,1,4), (3,5,1), (5,1,4), (5,5,1), (5,1, 21)):
        if gcd(a,b) != 1:
            continue
        # The second value is Phi_p(a^p,b^p). Its p-adic factor is removed first.
        wild = int((a-b) % p == 0)
        norm = sum(a**(p*j)*b**(p*(p-1-j)) for j in range(p))//p**wild
        verify(p, factorint(norm), lambda q: pow(a*pow(b,-1,q),p,q),
               int(a % 2 == b % 2) + wild)
        counts[1] += 1
    return tuple(counts)


def check_fixed_quadratic_splitting():
    def insert_vector(basis, v):
        while v:
            pivot = v.bit_length()-1
            if pivot not in basis:
                basis[pivot] = v
                break
            v ^= basis[pivot]

    reports = []
    for p in (37, 41, 97):
        d = (p-1) & -(p-1)
        g = int(primitive_root(p))
        subgroup = [pow(g, d*j, p) for j in range((p-1)//d)]
        cosets = [[h*pow(g,j,p) % p for h in subgroup] for j in range(d)]
        basis = {}
        split = excluded = None
        for k in range(2, 2002, 2):
            q = k*p**2+1
            if not isprime(q):
                continue
            z = pow(int(primitive_root(q)), (q-1)//p, q)
            assert z != 1
            mask = 0
            for j, coset in enumerate(cosets):
                pi = prod(1-pow(z,h,q) for h in coset) % q
                sign = pow(pi, (q-1)//2, q)
                assert sign in (1,q-1)
                mask |= int(sign == q-1) << j
            other_half = mask ^ (mask >> (d//2))
            assert other_half % (1 << (d//2)) == ((1 << (d//2))-1)*int(q % 4 == 3)
            if mask == 0 and split is None:
                split = q
            if mask and q % 4 == 1 and excluded is None:
                excluded = q
            for _ in range(d):
                insert_vector(basis, mask)
                mask = (mask >> 1) | ((mask % 2) << (d-1))
            if len(basis) == d//2+1 and excluded and (split or p == 97):
                break
        assert len(basis) == d//2+1 and excluded and (split or p == 97)
        reports.append((p, len(basis), excluded, split))

    p = 2147483867
    certify_prime(p)
    witnesses = {}
    for k in range(2, 5000, 2):
        q = k*p*p+1
        if not isprime(q):
            continue
        # A unit with order divisible by p^2 modulo every prime divisor certifies q.
        assert p*p > k and any(pow(a,q-1,q) == 1 and gcd(pow(a,(q-1)//p,q)-1,q) == 1
                               for a in range(2,100))
        if q % 4 == 3:
            key = "3 mod 4"
        else:
            digit = pow(-p,(q-1)//4,q)
            assert digit in (1,q-1)
            key = "split" if digit == 1 else "quartic obstruction"
        witnesses.setdefault(key,(k,q))
        if len(witnesses) == 3:
            break
    assert len(witnesses) == 3
    return reports, witnesses


def check_marked_wild_units():
    reports = []
    for p in (37, 41, 43, 47, 71):
        g = int(primitive_root(p))
        d = (p-1) & -(p-1)
        m = (p-1)//d
        H = {pow(g, d*j, p) for j in range(m)}
        if d == 2:
            A = {(-h) % p for h in H}
        else:
            a = next(a for a in (g, pow(g,-1,p))
                     if pow((1-pow(a,-m,p)) % p,(p-1)//2,p) == p-1)
            A = {a*h % p for h in H}
        residual = prod((h-1)*pow(h,-1,p) % p for h in A) % p
        if p % 8 == 7:
            assert pow(2,-1,p) not in A and m % 2 == 1
        else:
            assert pow(residual, (p-1)//2, p) == p-1
        q = next(q for q in range(1+2*p**2, 1+100*p**2, 2*p**2) if isprime(q))
        z = pow(int(primitive_root(q)), (q-1)//p, q)
        signs = {}
        for t in range(1,p):
            xi = pow(z,t,q)
            top = prod(1-pow(xi,h-1,q) for h in A) % q
            bottom = prod(1-pow(xi,h,q) for h in A) % q
            marked = top*pow(bottom,-1,q) % q
            projection = -prod(pow(xi,h,q)-xi for h in A) * pow(bottom,-1,q) % q
            assert projection == pow(xi,m,q)*marked % q
            signs[t] = 1 if pow(marked,(q-1)//2,q) == 1 else -1
        if d == 2:
            norm = 1 if pow(2,m,p) == 1 else -1
            norm_sign = 1 if pow(norm,(q-1)//2,q) == 1 else -1
            for t in (1,g):
                assert prod(signs[t*h % p] for h in H) == norm_sign
        reports.append((p,q,sum(v == -1 for v in signs.values())))
    return reports


def check_divided_cofactor_characters():
    from sympy import jacobi_symbol
    p = 7
    primes = [q for q in range(1+2*p*p, 10000, 2*p*p) if isprime(q)][:6]
    assert len(primes) == 6
    roots = [primes[2*i]*primes[2*i+1]**2 for i in range(3)]
    divides = (4,2,8)
    cofactors = [root**power for root,power in zip(roots,divides)]
    for i,root in enumerate(roots):
        assert gcd(root,prod(roots[:i]+roots[i+1:])) == 1
        assert factorint(root)[primes[2*i]] == 1
    for wild, sign, h in product((None,0), (-1,1), (1,2)):
        powers = [p**int(i == wild)*R**p for i,R in enumerate(cofactors)]
        c = p*(p-1)*(p-2)//3
        digits = [2*c*(sum(powers)-P) for P in powers]
        modulus = [4,p,*primes]
        conditions = [p**int(wild is None)*sign*pow(p,-h,4) % 4, 1]
        for i in range(3):
            for q in primes[2*i:2*i+2]:
                conditions.append(digits[i]*p**int(wild is None)*sign*pow(p,-h,q) % q)
        U = int(crt(modulus, conditions)[0])
        assert U % 2 == 1 and gcd(U,p*prod(roots)) == 1
        for C,digit in zip(roots,digits):
            assert jacobi_symbol(C,U) == jacobi_symbol(digit,C)
    return tuple(roots), divides


def check_trace_after_removing_coordinate_sum():
    p, r = 67, 2411
    assert isprime(r) and r % p == p-1 and r % 4 == 3
    modulus = r*r
    evaluate = quadratic_fibre_trace(p, r, 2, (1157,1467))
    first = (1,192,4047264)
    moved = (1,192+r,1737526)
    inverse_exponent = pow(p,-1,r*(r-1))
    R = []
    for i,a in enumerate(first):
        side = sum(first)-a
        t = pow(side*p**int(i == 0), inverse_exponent, modulus)
        cofactor = -a*pow(t,-1,r) % r
        assert pow(cofactor,(r-1)//2,r) == 1
        R.append(cofactor)
    assert R == [847,125,1429] and sum(first) % r != 0
    first_value = evaluate(first,p)[1]
    moved_value = evaluate(moved,p)[1]
    assert (first_value,moved_value) == (49*r,585*r)
    assert evaluate(first,p*p)[1] % r == 1450
    # The square subgroup has odd order. Both signs can occur on each divided root.
    for depth in (1,2,8,53):
        for C in R:
            even_root = pow(C,pow(2**depth,-1,(r-1)//2),r)
            assert pow(even_root,2**depth,r) == C and pow(-even_root,2**depth,r) == C
            assert pow(even_root,(r-1)//2,r) == 1 and pow(-even_root,(r-1)//2,r) == r-1

    # A second prime is one modulo four, so choosing the other square root preserves its sign.
    p, r = 59, 353
    modulus = r*r
    evaluate = quadratic_fibre_trace(p,r,3,(292,279))
    inverse_exponent = pow(p,-1,r*(r-1))
    vectors = []
    for t,u,first_digit,second_digit in ((272,106216,159,127),(316,87816,342,119)):
        first = (1,t,u)
        moved_t = t+r
        moved = (1,moved_t,pow(-1-pow(moved_t,p,modulus),inverse_exponent,modulus))
        assert sum(first) % r and evaluate(first,p)[1] == first_digit*r
        assert evaluate(moved,p)[1] == second_digit*r and (second_digit-first_digit) % r
        signs = []
        for i,a in enumerate(first):
            root = pow((sum(first)-a)*p**int(i == 0),inverse_exponent,r)
            cofactor = -a*pow(root,-1,r) % r
            assert pow(cofactor,(r-1)//2,r) == 1
            signs.append(int(pow(cofactor,(r-1)//4,r) != 1))
        vectors += [tuple(signs),tuple(1-v for v in signs)]
    assert vectors == [(1,1,0),(0,0,1),(1,0,1),(0,1,0)]
    assert all(any(sum(a*b for a,b in zip(mask,vec)) % 2 for vec in vectors)
               for mask in product((0,1),repeat=3) if any(mask))
    return (67,2411,49,585,1450), (59,353,vectors)


def check_forced_coordinate_sum_factor():
    p, r, precision = 47, 751, 6
    modulus = r**precision
    evaluate = quadratic_fibre_trace(p,r,3,(523,640),precision)
    t = 6
    a3 = pow(-1-pow(t,p,modulus),pow(p,-1,(r-1)*r**(precision-1)),modulus)
    coords = (1,t,a3)
    S = sum(coords)
    assert valuation(S,r) == 1
    weights = [pow(a,p-1,r) for a in coords]
    H = sum(P*pow(a,-1,r)*((sum(weights)-P)*pow(2,-1,r))**2
            for a,P in zip(coords,weights)) % r
    c = p*(p-1)*(p-2)//3
    layers = [evaluate(coords,p**k)[1] for k in (1,2,3)]
    assert (layers[0] + 8*S*c*H) % r**2 == 0 and c*H % r
    differences = (layers[1]-p*layers[0], layers[2]-(p+p**3)*layers[1]+p**4*layers[0])
    assert differences[0] % r**3 == 0 and differences[1] % r**5 == 0
    return (p,r,H), [valuation(z % modulus,r) if z % modulus else precision for z in differences]


def check_trace_polynomial_at_one():
    z, x = symbols("z x")
    p = 5
    # Each factor represents the coefficients of (X-zeta^(1/a))^(2a-2)
    # in the group ring of mu_p over Z[X]. Lambda takes coefficients 1 minus p-1.
    values = [Poly(0,x) for _ in range(p)]
    values[1] = Poly(1,x)
    for a in range(1,p):
        h = pow(a,-1,p)
        for _ in range(2*a-2):
            values = [piece*Poly(x,x)-values[(j-h) % p] for j,piece in enumerate(values)]
    Q = (values[1]-values[-1]).as_expr()
    phi = cyclotomic_poly(p,x)
    from sympy import diff, factorial
    F = Q/phi**(p-2)
    derivatives = []
    term = F
    for j in range(1,4):
        term = x*diff(term,x)
        derivatives.append(term.subs(x,1)/factorial(j))
    assert derivatives[0] == -(p-1)*(p-2)//3 and derivatives[1] == 0 and derivatives[2] != 0
    assert (Q+x**((p-1)*(p-2))*Q.subs(x,1/x)).expand() == 0
    # (1,1,-2) lies on the common tangent for equal test weights.
    assert sum(t**3 for t in (1,1,-2)) == -6
    return Q, derivatives


def check_scaled_and_original_trace_limits():
    """Check the homogeneous trace against independent 5-adic limits on factored test inputs."""
    p = 5
    roots = (101, 151, 251)
    V = prod(roots)
    precision = 8
    target = p**precision
    Q, _ = check_trace_polynomial_at_one()
    coefficients = [int(a) for a in reversed(Poly(Q).all_coeffs())]

    def homogeneous(coeffs, a, b, modulus):
        degree = len(coeffs) - 1
        return sum(c*pow(a, i, modulus)*pow(b, degree-i, modulus)
                   for i, c in enumerate(coeffs)) % modulus

    def residue(x):
        return x.numerator*pow(x.denominator, -1, target) % target

    rows = []
    for case in (0, 1):
        denominators = (p**11 if case else 1, 1, 1)
        weights = [r**p * (p if case and i == 0 else 1) for i, r in enumerate(roots)]
        L = [v*((sum(weights)-v)//2)**2 for v in weights]
        if case:
            limit = Fraction(L[0], p*V**2)
            assert all(valuation(limit.denominator, r) == 2 for r in roots[1:])
        else:
            logs = [sum((Fraction((-1)**(k-1)*(r-1)**k, k) for k in range(1, 15)), Fraction(0))
                    for r in roots]
            # For k >= 15, 2k - v_5(k) exceeds the precision.
            limit = -4*sum(v*z for v, z in zip(L, logs))/V**2
        for multiplier in (1, 7):
            expected = residue(limit if case else multiplier*limit)
            assert expected
            for b in (precision+1, precision+2):
                N = multiplier*p**b
                normalization = p**((3-case)*(p-2) + (1 if case else b))
                modulus = normalization*target
                pairs = [(pow(r, N, modulus), pow(B, N, modulus)) for r, B in zip(roots, denominators)]
                M = [pow(homogeneous([1]*p, a, B, modulus), p-2, modulus) for a, B in pairs]
                T = [homogeneous(coefficients, a, B, modulus) for a, B in pairs]
                raw = sum(v*T[i]*M[(i+1) % 3]*M[(i+2) % 3] for i, v in enumerate(L)) % modulus
                assert raw % normalization == 0
                obtained = raw//normalization*pow(V*V, -1, target) % target
                assert obtained == expected, (case, multiplier, b, obtained, expected)
            rows.append((case, multiplier, expected))
    return target, rows


def check_least_common_trace_denominator():
    """Exercise single, unequal and cancelling equal pole orders at the same prime."""
    p, r = 5, 101
    Q, _ = check_trace_polynomial_at_one()
    polynomial = Poly(Q)
    primitive = int(primitive_root(r))
    residues = [pow(primitive, 4, r), pow(primitive, 8, r), primitive]
    roots = [int(crt([100, r], [1, x])[0]) for x in residues]
    assert pow(roots[2], (r-1)//2, r) == r-1

    def edge(R):
        y = R**p
        value = sum(y**j for j in range(p))//p
        numerator, remainder = divmod(int(polynomial.eval(y)), p**(p-2))
        assert remainder == 0 and gcd(numerator, value) == 1
        return value, numerator

    period = 100*r
    if valuation(edge(roots[0])[0], r) > 1:
        roots[0] += period
    examples = {}
    for digit in range(r):
        Rs = (roots[0], roots[1]+digit*period, roots[2])
        values, numerators = zip(*(edge(R) for R in Rs))
        orders = tuple(valuation(v, r) for v in values)
        assert orders[0] == 1 and orders[1] >= 1 and orders[2] == 0
        L = [R**p for R in Rs]
        L = [x*((sum(L)-x)//2)**2 for x in L]
        assert all(x % r for x in L)
        denominator = lcm(*values)
        common = prod(values)//denominator
        reduced = sum(w*t*(denominator//v)**(p-2) for w, t, v in zip(L, numerators, values))
        old = sum(L[i]*numerators[i]*prod(values[h]**(p-2) for h in range(3) if h != i)
                  for i in range(3))
        assert old == reduced*common**(p-2) and gcd(prod(Rs), r) == 1
        new_order = valuation(reduced, r)
        same = orders[0] == orders[1]
        if not same:
            assert new_order == 0
        state = "unequal" if not same else ("equal, cancellation" if new_order else "equal, unit")
        examples.setdefault(state, (digit, orders, valuation(old, r), new_order))
    assert len(examples) == 3
    return examples


def check_opposite_pair_resultant():
    """Compute the whole p=5, N=5 product by grouping its 400 ordered pairs into Galois orbits."""
    p = 5
    x = symbols("x")
    cyclotomic = Poly(cyclotomic_poly(p*p, x), x)
    X = Poly(x, x)
    norms = []
    for j in range(1, p*p):
        if j % p == 0:
            continue
        Y = (X**j) % cyclotomic
        terms = (X*(Y-1), Y*(X-1), 1-X*Y)
        value = sum((v**p for v in terms), Poly(0, x)) % cyclotomic
        norms.append(abs(int(cyclotomic.resultant(value))))
    assert len(norms) == 20 and all(z and valuation(z, p) == 2*p for z in norms)
    resultant = prod(norms)
    assert valuation(resultant, p) == 200
    residues = []
    for r, a, b in ((151, 127, 94), (251, 204, 80), (1051, 644, 619)):
        assert resultant % r == 0 and all(pow(z, p*p, r) == 1 and pow(z, p, r) != 1 for z in (a,b))
        assert sum(pow(z, p, r) for z in (a*(b-1), b*(a-1), 1-a*b)) % r == 0
        residues.append((r, valuation(resultant, r)))
    return len(norms), valuation(resultant, p), residues


def check_inert_common_pole_cancellation():
    """Verify marked local Fermat points and a simple zero after the common pole is removed."""
    examples = ((37, 38333, 12521, 7845, 2, 12693, (27788, 34149)),
                (97, 3274333, 2746146, 1746789, -1, 2065487, (1073950, 2963832)))
    results = []
    for p, r, a, b, wild, first, expected in examples:
        assert isprime(p) and isprime(r) and r % (p*p) == 1
        coords = (1, a, b)
        S = sum(coords)
        sides = [S-c for c in coords]
        assert sum(pow(c, p, r) for c in coords) % r == 0
        scale = pow(sides[0]*(p if wild == 0 else 1), -1, r)
        assert all(pow(scale*h*(p if i == wild else 1), (r-1)//p, r) == 1 for i, h in enumerate(sides))
        xs = [-c*pow(h, -1, r) % r for c, h in zip(coords, sides)]
        assert all(pow(z, p*p, r) == 1 and pow(z, p, r) != 1 for z in xs[:2])
        assert pow(xs[2], (r-1)//2, r) == r-1
        readings = []
        for t in (first, first+r):
            mod = r**3
            a_lift, b_lift = a+r*t, b
            for _ in range(2):
                defect = 1+pow(a_lift, p, mod)+pow(b_lift, p, mod)
                b_lift = (b_lift-defect*pow(p*pow(b_lift, p-1, mod), -1, mod)) % mod
            lifts = (1, a_lift, b_lift)
            assert sum(pow(c, p, mod) for c in lifts) % mod == 0
            inverses = [pow(sum(lifts)-c, -1, mod) for c in lifts]
            ys = [pow(-c*inv, p, mod) for c, inv in zip(lifts, inverses)]
            P = [-pow(c, p, mod)*inv % mod for c, inv in zip(lifts, inverses)]
            weights = [v*((sum(P)-v)*pow(2, -1, mod))**2 % mod for v in P]
            assert all(w % r for w in weights)
            numerator = 0
            for w, y in zip(weights[:2], ys[:2]):
                divisor = (pow(y, p, mod)-1)*pow(y-1, -1, mod) % mod
                assert valuation(divisor, r) == 1
                # Only the omitted-root conjugate in (H136) survives modulo r^2.
                small = r*r
                z = pow(y % r, r, small)
                Q = (-1)**((p-1)//2)*(pow(z, -1, small)-z)*z*pow(p, -1, small) % small
                for h in range(2, p):
                    Q = Q*pow(y-pow(z, pow(h, -1, p), small), 2*h-2, small) % small
                numerator += w*Q*pow(divisor//r, -(p-2), small)
            residue = numerator % (r*r)
            assert residue % r == 0
            readings.append(residue//r)
        assert tuple(readings) == expected and readings[0] != readings[1]
        results.append((p, r, xs, (readings[1]-readings[0]) % r))
    return results


def check_original_marked_characters_on_trace_primes():
    """Evaluate the actual power-ideal condition at deep common poles and at shallow trace primes."""
    split_rows = []
    for p, r, a, b, expected in ((37, 38333, 12521, 7845, (27, 30, 26)),
                                  (97, 3274333, 2746146, 1746789, (75, 75, 68))):
        coords = (1, a, b)
        roots = [pow(-c*pow(sum(coords)-c, -1, r), p, r) for c in coords[:2]]
        logs = {pow(roots[0], i, r): i for i in range(p)}
        change = logs[roots[1]]
        first = []
        relative = []
        for s in range(3):
            j, k = coords[(s+1) % 3], coords[(s+2) % 3]
            def raw(z):
                value = 1
                for h in range(1, p):
                    v = pow(z, pow(h, -1, p), r)
                    factor = (j+v*k)*pow(j+pow(v, -1, r)*k, -1, r) % r
                    value = value*pow(factor, h, r) % r
                return value
            u, v = [raw(z) for z in roots]
            first.append(logs[pow(u, (r-1)//p, r)])
            relative.append(logs[pow(v*pow(u, -change, r), (r-1)//(p*p), r)])
        assert tuple(first) == expected
        assert tuple(relative) == ((27, 31, 27) if p == 37 else (0, 0, 0))
        split_rows.append((p, r, change, first, relative))

    shallow_rows = []
    examples = ((37,73,5,(22,3),(1,6,445),(12,36,33)),
                (67,2411,2,(1157,1467),(1,192,4047264),(45,48,44)),
                (59,353,3,(292,279),(1,272,106216),(28,50,17)),
                (59,353,3,(292,279),(1,316,87816),(33,44,11)),
                (271,541,2,(17,529),(1,582,146653),(175,166,218)))
    for p, r, delta, z, coords, expected in examples:
        multiply, inverse, power = quadratic_arithmetic(r, delta)
        assert sum(pow(a, p, r) for a in coords) % r == 0 and isprime(r)
        roots = [power(z, a) for a in range(p)]
        assert len(set(roots)) == p and power(z, p) == (1, 0)
        exponent = (r*r-1)//p
        assert exponent % p
        values = []
        for s in range(3):
            j, k = coords[(s+1) % 3], coords[(s+2) % 3]
            raw = (1, 0)
            for h in range(1, p):
                u = pow(h, -1, p)
                x, y = roots[u], roots[-u]
                numerator = ((j+k*x[0]) % r, k*x[1] % r)
                denominator = ((j+k*y[0]) % r, k*y[1] % r)
                factor = multiply(numerator, inverse(denominator))
                raw = multiply(raw, power(factor, h))
            values.append(-roots.index(power(raw, exponent))*pow(exponent, -1, p) % p)
        assert tuple(values) == expected
        assert any(values[(i+1) % 3]*(2-x) % p != 4 for i, x in enumerate(values))
        assert not any(all(values[(w+j) % 3] == x for j, x in enumerate((1,0,2))) for w in range(3))
        shallow_rows.append((p, r, tuple(values)))
    return split_rows, shallow_rows


def shallow_phase_census(p, r, delta, z):
    multiply, inverse, power = quadratic_arithmetic(r, delta)
    assert isprime(p) and isprime(r) and r % p == p-1 and (r*r-1) % (p*p)
    assert power(z, p) == (1, 0) and z != (1, 0)
    exponent = (r*r-1)//p
    roots = [power(z, i) for i in range(p)]
    zv = roots[-1]
    local_log = {(1, 0): 0}
    for u in range(r):
        v = multiply(((u+z[0]) % r, z[1]), inverse(((u+zv[0]) % r, zv[1])))
        local_log[v] = -roots.index(power(v, exponent))*pow(exponent, -1, p) % p
    assert len(local_log) == r+1
    characters = []
    for t in range(r):
        d = 0
        for k in range(1, p):
            a, b = roots[k], roots[-k]
            v = multiply(((t+a[0]) % r, a[1]), inverse(((t+b[0]) % r, b[1])))
            d += pow(k, -1, p)*local_log[v]
        characters.append(d % p)
    counts = [0, 0, 0, 0]
    tested = 0
    inv_p = pow(p,-1,r-1)
    for t in range(1,r):
        b = pow((-1-pow(t,p,r)) % r, inv_p, r)
        if not b:
            continue
        tested += 1
        coords = (1,t,b)
        v = [characters[coords[(i+1)%3]*pow(coords[(i+2)%3],-1,r)%r] for i in range(3)]
        if all(v[(i+1)%3]*(2-x)%p==4 for i,x in enumerate(v)):
            counts[0] += 1
        for w in range(3):
            if all(v[(w+j)%3]==x for j,x in enumerate((1,0,2))):
                counts[w+1] += 1
    assert tested == r-2 and counts == [0, 0, 0, 0]
    return p, r, tested, counts


def check_original_period_two_witness():
    p, r = 271, 541
    modulus = r*r
    assert isprime(p) and isprime(r) and r == 2*p-1
    coords = (1,582,146653)
    assert sum(pow(a,p,modulus) for a in coords) % modulus == 0
    xs = [-a*pow(sum(coords)-a,-1,r) % r for a in coords]
    assert xs == [365,301,540] and pow(xs[0],(r-1)//2,r) == r-1
    local = quadratic_fibre_trace(p,r,2,(17,529))
    at_p = local(coords,p)[1]
    at_cube = local(coords,p**3)[1]
    assert at_p == 528*r and at_cube == 316*r and local(coords,p*p)[1] % r == 327
    slope = (at_cube-at_p)//r*pow(p**3-p,-1,r) % r
    constant = (at_p//r-slope*p) % r
    zero = -constant*pow(slope,-1,r) % r
    assert (constant,slope,zero) == (65,385,316)
    assert pow(zero,(r-1)//2,r) == 1 and pow(p,(r-1)//2,r) == r-1
    d = lcm(*(int(n_order(x, r)) for x in xs))
    modulus_for_period = r*d//p**valuation(d, p)
    order = int(n_order(p, modulus_for_period))
    signed = order//2 if order % 2 == 0 and pow(p, order//2, modulus_for_period) == modulus_for_period-1 else order
    assert (d, modulus_for_period, signed) == (540, 292140, 540)
    return (p,r,constant,slope,zero), (at_p//r,at_cube//r,327)


def check_interpolation_at_cofactor_primes():
    """Three split local Fermat branches. Test simultaneous prescribed unit signs on one scaled tower."""
    p = 5
    support = ((101,1),(151,2),(251,1))
    step = lcm(*(q-1 for q,e in support))
    scale = p*prod(q**((p-2)*e) for q,e in support)
    growth = p**step

    def make_row(q, e):
        initial_order = (p-2)*e
        ram = valuation(growth-1,q)
        digits = initial_order+ram+2*p+3
        modulus = q**(digits+2*e)
        period = modulus//q*(q-1)
        zeta = pow(int(primitive_root(q)),period//p,modulus)
        assert zeta % q != 1 and pow(zeta,p,modulus) == 1
        ratio = zeta
        target = 1+q**(p*e)
        for _ in range((digits+2*e).bit_length()):
            ratio = (ratio-(pow(ratio,p,modulus)-target)*pow(p*pow(ratio,p-1,modulus),-1,modulus)) % modulus
        coords = (q**e,-ratio,1)
        assert sum(pow(a,p,modulus) for a in coords) % modulus == 0
        sides = [sum(coords)-a for a in coords]
        x = [-a*pow(side,-1,modulus) % modulus for a,side in zip(coords,sides)]
        P = [-pow(a,p,modulus)*pow(side,-1,modulus) % modulus for a,side in zip(coords,sides)]
        weight = [v*((sum(P)-v)*pow(2,-1,modulus))**2 % modulus for v in P]

        def value(y):
            total = 0
            for t in range(1,p):
                W = 1
                for a in range(1,p):
                    z = pow(zeta,t*pow(a,-1,p) % p,modulus)
                    factor = (y-z)*pow(1-y*z,-1,modulus) % modulus
                    W = W*pow(factor,a,modulus) % modulus
                total += (pow(zeta,-t,modulus)-pow(zeta,t,modulus))*W
            return total*pow(p,-1,modulus) % modulus

        inverse_p = pow(p,-1,modulus//q)
        units = [pow(pow(z,p,modulus),inverse_p,modulus) for z in x[1:]]
        assert all((z-1) % q**e == 0 for z in units)

        def limit(n):
            ys = (0,pow(units[0],n,modulus),pow(units[1],n,modulus))
            raw = sum(v*value(y) for v,y in zip(weight,ys)) % modulus
            assert raw % q**(2*e) == 0
            return raw//q**(2*e)

        assert (limit(p*p)-p*limit(p)) % q**e == 0 and limit(p) % q
        intercept = limit(0)
        tangent = (limit(1)-intercept) % q
        assert valuation(intercept,q) == initial_order and tangent != 0
        nu = 0
        for j in range(digits):
            f = limit(nu)
            assert f % q**j == 0
            nu += q**j*(-(f//q**j)*pow(tangent,-1,q) % q)
        assert limit(nu) % q**digits == 0 and valuation(nu,q) == initial_order
        adjustment = (nu//q**initial_order)*pow(scale//q**initial_order,-1,q**ram) % q**ram
        return q, initial_order, ram, period, limit, nu, adjustment, tangent

    rows = [make_row(q,e) for q,e in support]
    unit = int(crt([2*p]+[q**h for q,k,h,_,_,_,_,_ in rows],
                   [1]+[a for q,k,h,period,f,nu,a,tangent in rows])[0])
    base = scale*unit
    q0 = min((q for q, e in support), key=lambda q: valuation(q**(p-1)-1, p))
    depth = valuation(q0**(p-1)-1, p)
    target = p**(depth+1)
    generator = pow(q0, -2*(p-1), target)
    assert len({pow(generator, k, target) for k in range(p)}) == p

    def shell_choices(row, shell, order=2):
        q, d, h, period, limit, nu, adjustment, tangent = row
        slope = (base//q**d)*((growth-1)//q**h) % q
        n0 = 0
        for j in range(shell):
            index_modulus = q**(d+h+j+1)
            diff = (base*pow(growth, n0, index_modulus)-nu) % index_modulus
            digit = -(diff//q**(d+h+j))*pow(slope, -1, q) % q
            n0 += digit*q**j
        common = d+h+shell
        choices = {}
        for j in range(q):
            n = n0+q**shell*j
            diff = (base*pow(growth, n, q**(common+1))-nu) % q**(common+1)
            if diff % q**(common+1):
                character = pow(diff//q**common, (q-1)//order, q)
                if order == 2 and character == q-1:
                    character = -1
                choices.setdefault(character, n)
            if len(choices) == order:
                break
        assert len(choices) == order
        return choices

    for k in range(p):
        shells = [1+2*k if q == q0 else 1 for q, e in support]
        choices = [shell_choices(row, shell) for row, shell in zip(rows, shells)]
        periods = [q**(shell+1) for (q, e), shell in zip(support, shells)]
        for signs in product((1, -1), repeat=3):
            n = int(crt(periods, [c[sgn] for c, sgn in zip(choices, signs)])[0])
            for row, shell, expected in zip(rows, shells, signs):
                q, d, h, period, limit, nu, adjustment, tangent = row
                val = limit(base*pow(growth, n, period) % period)
                assert valuation(val, q) == d+h+shell
                digit = val//q**(d+h+shell)*pow(tangent, -1, q) % q
                assert pow(digit, (q-1)//2, q) == (1 if expected == 1 else q-1)
    # At a fixed valuation, the same digit gives all characters of orders two and p.
    choices = [shell_choices(row, 1, order=2*p) for row in rows]
    for row, options in zip(rows, choices):
        q, d, h, period, limit, nu, adjustment, tangent = row
        for character, n in options.items():
            val = limit(base*pow(growth, n, period) % period)
            leading = val//q**(d+h+1)*pow(tangent, -1, q) % q
            assert pow(leading, (q-1)//(2*p), q) == character
    periods = [q*q for q, e in support]
    count = 0
    for digits in product(*(options.values() for options in choices)):
        n = int(crt(periods, digits)[0])
        assert all(n % mod == digit % mod for mod, digit in zip(periods, digits))
        count += 1
    assert count == (2*p)**len(rows)
    # Keep the first unit digit fixed and check every possible second digit directly on the trace.
    second_digit_counts = []
    for row in rows:
        q, d, h, period, limit, nu, adjustment, tangent = row
        shell = 4
        start = next(iter(shell_choices(row, shell, order=2).values()))
        common = d + h + shell
        units = set()
        for digit in range(q):
            n = start + digit * q**(shell+1)
            val = limit(base * pow(growth, n, period) % period)
            assert valuation(val, q) == common
            units.add(val // q**common % (q*q))
        assert len(units) == q and len({x % q for x in units}) == 1
        second_digit_counts.append(len(units))
    return step, unit, [(q, k, h, nu % q**(k+h+2)) for q,k,h,period,f,nu,a,tangent in rows], (q0, depth, 8*p, count), second_digit_counts


if __name__ == "__main__":
    print("(H136)-(H137) trace polynomial and logarithmic jet:", check_trace_polynomial_at_one())
    print("(H138) a recurrent inert witness on every original adjacent pair:", check_original_period_two_witness())
    print("(H139)-(H141),(H144),(H151)-(H152),(H159) local roots, mixed characters and second digits:", check_interpolation_at_cofactor_primes())
    print("(H142) original and scaled limits in the two cases:", check_scaled_and_original_trace_limits())
    print("(H145)-(H146) removing the excess common denominators:", check_least_common_trace_denominator())
    print("(H147)-(H148) opposite-pair resultant at five:", check_opposite_pair_resultant())
    print("(H149) marked inert common poles, simple zeros in both cases:", check_inert_common_pole_cancellation())
    print("(H154)-(H155) original power-ideal readings at split and shallow trace primes:", check_original_marked_characters_on_trace_primes())
    print("(H157)-(H158) all residue degrees and normalized character product:", check_jacobi_readings_at_all_residue_degrees())
    census_rows = ((37,73,5,(22,3)), (59,353,3,(292,279)), (67,2411,2,(1157,1467)), (271,541,2,(17,529)))
    print("(H156) all projective nonzero triples and four marking counts:", [shallow_phase_census(*row) for row in census_rows])
    print("(H132)-(H133) coordinate sum factor and orders after combining layers:",check_forced_coordinate_sum_factor())
    print("(H134) residual trace primes, divided roots and local symbol vectors:",check_trace_after_removing_coordinate_sum())
    print("(H129)-(H130) wild units and their actual marking signs:",check_marked_wild_units())
    print("(H131) three cofactor characters with even original multiplicities:",check_divided_cofactor_characters())
    print("(H122) factored original and outer binary inputs:", check_quadratic_characters_on_marked_values())
    print("(H127)-(H128) conjugate radical ranks, split and excluded primes:", check_fixed_quadratic_splitting())
    print("(H108) forward and (H110) reverse Jacobi sums on factored rational inputs:", check_bottom_jacobi_rows())
    print("(H107),(H118) Jacobi products and trace denominators:", check_jacobi_product_in_cyclotomic_field())
    print("(H112) higher digit with trivial symbols in both directions:", check_higher_jacobi_digit_at_local_fermat_point())
    print("(H113)-(H118) original markings, trace digits, square classes and signed rational reconstruction:", check_cross_edge_coordinate_recovery())
    print("(H119) normalized trace at two and at the wild prime:", check_trace_at_two_and_p())
    print("(H120)-(H121) nonsplit prime, trace and unit derivative:", check_nonsplit_prime_of_the_trace_numerator())
    print("(H120) reciprocity for both cases and both numerator signs:", check_reciprocity_sign_for_trace())
    print("(H90)-(H94) local witnesses, compatible norm, unequal-depth unit tests:",
          check_two_prime_norm_obstructions())
    print("(H95) separate auxiliaries (q,r,aux,g,sign,tests,theta0) and common auxiliary "
          "(aux,g,sign,tests grouped by theta0=0,1,2):", check_auxiliary_character_on_actual_support())
    print("(H97) kernels and order histograms of two finite residue tables:", check_conjugate_quotient_relations())
    print("(H98) Phi_9 and Phi_27 valuation minor (six primes, determinant mod 3):",
          check_rational_norm_valuation_minor())
    weighted_reports = []
    print("Bottom-layer quotient (multiplicity; prime, labels, edge valuations, residual units):",
          check_bottom_layer_exceptional_readings(weighted_reports=weighted_reports))
    print("(H103) log_zeta(Lh,LG1,LG0) by place and the two orbit columns:", weighted_reports)
    print("(H100)-(H101) lattice kernels, diagonal sums' orders and actual generator norms:",
          check_transfer_and_six_residue_lattice())
    print("(H105) exact W_p identities and homogeneous degrees:", check_bottom_fermat_polynomial())
    print("(H3) first-case roots and error residues on the three cofactors:",
          check_first_case_real_bounds_model())
    print("(H72) gcd exponents for the two reduced products at b=1, 2, 3 and m=1, 2, 3:",
          check_cumulative_rational_tests())
    print("(H74) common period and witnesses (offset, coindex, prime):", check_small_coindex_periods())
    print("(H75) local witness projection and paired readings of multiplicities 1, 2, 37, 1369:",
          check_fixed_field_projection())
    print("(H76)-(H77) quotient matrices (A,B,b,wild,M,D_b,residual norm,Artin exponent):",
          check_fixed_cyclotomic_quotients())
    print("(29) actual sign checks and (H79),(H82) actual symbol matrices with wild lines:",
          check_rational_cofactor_sign_and_matrix())
    print("Mixed cofactor/root characters (q, 2^3, q/2^3, normalized, wild-unit checks):",
          check_mixed_cofactor_and_root_character())
    print("Three-root cofactors at 21001 (four marking rows and leading product digit):",
          check_three_root_cofactor_residues())
    print("(H81) three local rows, six unsuccessful inputs and simultaneous successful count:",
          check_one_input_on_three_primes())
    print("(H83),(H86) local CRT point (V,error mod 13,coefficients in ascending order,layers,gcds):",
          check_common_cofactor_modulus())
    print("Coordinate multiplicities and cross-power valuations:", check_complete_roots())
    check_real_cusp()
    print("Positive real cusp series verified at p=5, 7, 11, 13")
    print("Common first-unit tests (p, residue degree, line count):", check_first_unit())
    print("Normalized second-unit coefficients from Newton sums (p, branch count):",
          check_second_unit_newton())
    print("Ordered unmarked points modulo 6287, all four markings excluded:", check_marked_fibre())
    print("(H35) p=7 q=6287 (all, after exclusions, four base counts, projective lift counts):",
          check_marked_root_fibres())
    print("(H36) actual root-sum ratios passing their resultant mod 43^2:",
          check_root_slopes_mod_prime_square())
    print("Oriented weights 2, 4, 6, 8 at q=43 (phase rows, old roots mod 43^2):",
          check_negative_oriented_weights())
    print("All projectively marked branches at q=1429 and their weight-two phases:",
          check_positive_oriented_weights())
    print("Direct cusp residues and triangular circular-unit projections:", check_cofactor_weight_residues())
    print("Normalized cusp product at both labels (p, q, first nontrivial value):",
          check_normalized_cofactor_phase())
    print("(H48), (H51)-(H52), (H55)-(H56), (H58), including prime powers:",
          check_oriented_divisor_and_cyclic_product())
    print("(H36) slopes over F_6287^7 (distinct, base-field, H31 target or None):",
          count_geometric_slopes())
    print("Normalized root matches over F_6287^7 (marking, poles, actual triples, "
          "column sizes, independent sum-one triples, extra triples):",
          count_normalized_root_matches())
    print("Single-layer new-prime model, including actual g for all four marks:",
          check_single_layer_new_prime_model())
    print("One new edge across every layer:", check_single_edge_without_collisions())
    print("(H65), (H67) at p=37 with three prescribed multiplicities:",
          check_normalized_prime_and_later_layers())
    for label,(count,rows) in zip(("x","y","H"),enumerate_small_denominator()):
        print(f"Wild position {label}, p=5, B=11:",count)
        print("  (roots, h, g, k, digit, Fermat error):",rows)
