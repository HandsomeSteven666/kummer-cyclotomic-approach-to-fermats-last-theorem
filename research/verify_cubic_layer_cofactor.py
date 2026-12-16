"""Check cubic layer independence witnesses, cofactor multiplicities and local loss formulas."""

from itertools import permutations, product
from flint import fmpz_poly, nmod_poly
from sympy import isprime, n_order, primerange, primitive_root


def traces(x, y, z, modulus):
    ratios = [(-b*pow(a, -1, modulus)) % modulus for a, b in ((x,y),(y,z),(z,x))]
    return sum(ratios) % modulus, (3-sum(pow(a,-1,modulus) for a in ratios)) % modulus


def models(p, kappa, xi, r, modulus):
    z = pow(kappa*(1-xi), p**(r-1), modulus)
    m = 1 + z - pow(z, -1, modulus)
    return m % modulus, (m+1) % modulus


def valuation_mod(x, ell, precision):
    for i in range(precision):
        if x % ell:
            return i
        x //= ell
    return precision


def lift_phase(root, p, ell, precision):
    modulus = ell
    for _ in range(1, precision):
        error = (pow(root, p, modulus*ell)-1)//modulus
        root -= modulus * (error*pow(p*pow(root,p-1,ell), -1, ell) % ell)
        modulus *= ell
        root %= modulus
    assert pow(root,p,modulus) == 1
    return root


def local_cofactor_point(p, kappa, xi0, r, ell, weight):
    precision = p*weight+2
    modulus = ell**precision
    xi = lift_phase(xi0, p, ell, precision)
    s = ell**weight
    # The term after s^p/p has valuation 2*p*weight.
    alpha = xi * (1+pow(p,-1,modulus)*s**p) % modulus
    assert (pow(alpha,p,modulus)-1-s**p) % modulus == 0
    assert valuation_mod(xi-alpha,ell,precision) == p*weight
    e = p**(r-1)
    xyz = [pow(a,e,modulus) for a in (1+s,s-alpha,kappa*(1-alpha))]
    actual = traces(*xyz,modulus)
    reference = models(p,kappa,xi,r,modulus)
    return modulus, precision, xi, actual, reference


def check_ideal_root():
    count = clean = 0
    for p in (5,7,11,37):
        for ell in list(q for q in primerange(5, 1000) if (q-1)%p == 0)[:8]:
            xi0 = pow(int(primitive_root(ell)), (ell-1)//p, ell)
            for kappa,r,t in product((1,p),(2,3),(1,2)):
                modulus, precision, xi, actual, ref = local_cofactor_point(p,kappa,xi0,r,ell,t)
                assert min(valuation_mod(a-b,ell,precision) for a,b in zip(actual,ref)) == t
                e = p**(r-1)
                roots = [models(p,kappa,pow(xi,j,modulus),r,modulus)[0] for j in range(1,p)]
                dvalues = []
                for j in range(1,(p+1)//2):
                    u = kappa**2*(2-pow(xi,j,modulus)-pow(xi,-j,modulus)) % modulus
                    dvalues.append((2+pow(u,e,modulus)+pow(u,-e,modulus)) % modulus)
                disc = 1
                for j,d in enumerate(dvalues):
                    disc = disc*(-4*d) % modulus
                    for d0 in dvalues[:j]:
                        disc = disc*(d-d0)**4 % modulus
                direct = 1
                for j,root in enumerate(roots):
                    for other in roots[:j]:
                        direct = direct*(root-other)**2 % modulus
                assert direct == disc
                values = []
                for y in (actual[0],actual[1]-1):
                    a = b = 1
                    for rr in roots:
                        a = a*(y-rr) % modulus
                    for d in dvalues:
                        b = b*((y-1)**2+d) % modulus
                    assert a == b
                    values.append(valuation_mod(a,ell,precision))
                if disc % ell:
                    assert min(values) == t
                    clean += 1
                count += 1
    return count, clean


def rank(rows, prime):
    mat = [list(row) for row in rows]
    pos = 0
    for j in range(len(mat[0])):
        i0 = next((i for i in range(pos,len(mat)) if mat[i][j] % prime), None)
        if i0 is None:
            continue
        mat[pos], mat[i0] = mat[i0], mat[pos]
        pivot = pow(mat[pos][j], -1, prime)
        mat[pos] = [v*pivot % prime for v in mat[pos]]
        for i in range(pos+1,len(mat)):
            scale = mat[i][j]
            mat[i] = [(a-scale*b) % prime for a,b in zip(mat[i],mat[pos])]
        pos += 1
    return pos


def verify_cubic_window():
    p, roots = 37, (2,-3,37)
    selected, rows = [], []
    for t in range(2, 2000, 2):
        q = 3*t*p*p+1
        if not isprime(q):
            continue
        generator = int(primitive_root(q))
        rho = pow(generator, (q-1)//3, q)
        log3 = {pow(rho,i,q): i for i in range(3)}
        first = pow(generator, (q-1)//p, q)
        for j in range(1,p):
            xi = pow(first,j,q)
            if pow(p*(1-xi),(q-1)//p,q) != 1:
                continue
            coeffs = []
            for r in (2,3):
                params = traces(*(pow(a,p**r,q) for a in roots),q) + models(p,p,xi,r,q)
                for m in params:
                    a,b = (m+3*rho)%q,(m+3*rho*rho)%q
                    if a and b:
                        coeffs.append(log3[pow(a*pow(b,-1,q),(q-1)//3,q)])
            if len(coeffs) == 8 and rank(rows+[coeffs],3) > len(rows):
                rows.append(coeffs)
                selected.append((q,xi))
                if len(rows) == 8:
                    return selected, rows
    raise AssertionError("Eight cubic directions were not detected")


def verify_frobenius_example():
    p, q, xi, root = 37, 161543, 58057, 55637
    assert isprime(q) and pow(xi,p,q) == 1 and xi != 1
    assert (q-1) % (p*p) == 0 and pow(p*(1-xi),(q-1)//p,q) == 1
    assert pow(root,p,q) == 1 and root != 1
    params = models(p,p,xi,2,q)
    assert params == (137098,137099)
    for m,u,v,a,b in zip(params,(135067,128447),(47541,102245),(25,16),(13,10)):
        assert (u**3-m*u*u+(m-3)*u+1) % q == 0
        assert (v*(1-u))%q == 1
        assert pow(u,(q-1)//p,q) == pow(root,a,q)
        assert pow(v,(q-1)//p,q) == pow(root,b,q)
        assert (a*a+a*b+b*b)%p != 0
    eta_order = int(n_order(p*(1-xi)%q,q))
    assert eta_order == 4366 and n_order(p,eta_order//p) == 58
    profile = []
    for r in range(2,60):
        m0,m1 = models(p,p,xi,r,q)
        assert (m0,m1) == models(p,p,xi,r+58,q)
        profile.append(tuple(len(nmod_poly([1,(m-3)%q,-m%q,1],q).roots()) for m in (m0,m1)))
    assert profile[:4] == [(3,3),(3,0),(0,3),(0,0)]
    return {pair: profile.count(pair) for pair in sorted(set(profile))}


def check_loss():
    verified = 0
    for p,b in product((5,7,11,13),(1,2)):
        n = p**b
        for a,c in ((0,0),(1,0),(p,2*p),(3,p+2),(1,2),(p,p)):
            # Brute-force the span of a Frobenius vector and its cyclic conjugate.
            group_size = len({((i*a+j*c)%n,(i*c-j*(a+c))%n)
                              for i,j in product(range(n),repeat=2)})
            if p%3 == 2:
                expected = p**(2*(b-min(valuation_mod(a,p,b),valuation_mod(c,p,b))))
            else:
                eigen = [x for x in range(n) if (x*x+x+1)%n == 0]
                expected = p**sum(b-valuation_mod(c-lam*a,p,b) for lam in eigen)
            assert group_size == expected
            verified += 1
    return verified


def check_cusp_fibers():
    checked = 0
    for p,e in ((5,1),(7,1),(11,1),(37,1),(5,5),(7,7),(11,11),(5,25),(7,49)):
        order = max(p,e)
        cyclo = fmpz_poly([int(i % (order//p) == 0) for i in range(order-order//p+1)])
        t = fmpz_poly([0,1])
        powers = [fmpz_poly([1])]
        for _ in range(1,order):
            powers.append((powers[-1]*t) % cyclo)
        xi = powers[order//p]
        for kappa in (1,p):
            eta = kappa*(1-xi)
            cusps = []
            for i,j in product(range(e),repeat=2):
                u, v = powers[i], powers[j]
                small = (eta*v) % cyclo
                candidates = ((1,-u,small),(small,(-u*small)%cyclo,-1))
                if e == 1:
                    candidates = ((1,-xi,eta),(eta,(-xi*eta)%cyclo,-xi))
                for branch,triple in enumerate(candidates):
                    for rotation in range(3):
                        x,y,z = triple[rotation:]+triple[:rotation]
                        a,b,c = kappa*(y-x)+z,kappa*(x-y)+z,kappa*(x+y)-z
                        if (a**p+b**p+c**p) % cyclo == 0:
                            cusps.append((i,j,branch,rotation))
                            assert any(v0 == 0 or (not isinstance(v0,int) and v0 % cyclo == 0)
                                       for v0 in (a,b,c))
                        checked += 1
            expected_i = 0 if e == 1 else order//p
            assert cusps == [(expected_i,0,0,j) for j in (range(3) if kappa == 1 else (0,))]
    return checked


def check_increment_example():
    # Construct a nontrivial increment without imposing a global Fermat equation.
    # At the first level a nontrivial p-th root twist changes the residue roots.
    p, ell, t = 5, 101, 3
    precision = t+3
    modulus = ell**precision
    xi0 = pow(int(primitive_root(ell)),(ell-1)//p,ell)
    xi = lift_phase(xi0,p,ell,precision)
    eta = p*(1-xi) % modulus
    v = eta*(1+ell**t) % modulus
    u = -xi*xi % modulus
    depths = []
    for r in range(1,7):
        e = p**(r-1)
        actual = traces(1,pow(u,e,modulus),pow(v,e,modulus),modulus)
        model = traces(1,pow(-xi,e,modulus),pow(eta,e,modulus),modulus)
        depths.append(min(valuation_mod(a-b,ell,precision) for a,b in zip(actual,model)))
    assert depths == [0,3,4,4,4,4]
    return depths


def check_symmetric_ideal_bounds():
    checked = 0
    for ell in (7,11,31,101):
        precision = 6
        modulus = ell**precision
        for z0 in (1,-1,2,1+ell,-1+ell):
            target = (1,z0 % modulus,-pow(z0,-1,modulus) % modulus)
            for dx,dy in product((ell,ell**2,-ell**3,0),repeat=2):
                x,y = target[0]+dx,target[1]+dy
                actual = (x,y,-pow(x*y,-1,modulus) % modulus)
                d1 = sum(actual)-sum(target)
                d2 = sum(pow(a,-1,modulus) for a in actual)-sum(pow(a,-1,modulus) for a in target)
                k = min(valuation_mod(d1,ell,precision),valuation_mod(d2,ell,precision))
                matching = max(min(valuation_mod(a-b,ell,precision) for a,b in zip(actual,order))
                               for order in permutations(target))
                assert matching <= k <= 2*matching
                checked += 1
    return checked


def check_first_layer_phases():
    for p,ell in ((5,101),(7,197),(11,727),(37,161543)):
        xi0 = pow(int(primitive_root(ell)),(ell-1)//p,ell)
        for kappa,t in product((1,p),(1,2)):
            modulus,precision,xi,actual,_ = local_cofactor_point(p,kappa,xi0,1,ell,t)
            target = traces(1,-xi,kappa*(1-xi),modulus)
            assert min(valuation_mod(a-b,ell,precision) for a,b in zip(actual,target)) == t


if __name__ == "__main__":
    print("Ideal roots checked, including simple rational norm reductions:", check_ideal_root())
    places, rows = verify_cubic_window()
    print("Eight independent cubic characters, witnesses (prime, phase):", places)
    print("Residue matrix modulo 3:", rows)
    print("Split profiles over the full 58-layer period:", verify_frobenius_example())
    print("Local loss checks:", check_loss())
    print("Characteristic-zero fiber points checked:", check_cusp_fibers())
    print("Trace ideal increment and stabilization:", check_increment_example())
    print("Symmetric gcd precision checks:", check_symmetric_ideal_bounds())
    check_first_layer_phases()
