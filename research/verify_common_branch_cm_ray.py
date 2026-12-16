"""Exact polynomial and finite-precision checks for the two CM ray directions."""
from itertools import combinations
from math import gcd

from flint import fmpz_mod_poly_ctx, nmod_poly
from sympy import primerange, symbols

from verify_non_cubic_kummer_branches import invariant


def cubic_identities():
    x, y, z, w = symbols("x y z w")
    from sympy import cancel, prod
    orbit = [w, -1 / (1 + w), -(1 + w) / w]
    alpha = sum(orbit)
    beta = sum(1 / t for t in orbit)
    j = (w*w+w+1)**3 / (w*(w+1))**2
    assert cancel(alpha + beta + 3) == cancel(alpha * beta + j - 9) == 0
    f = x**3 - alpha*x*x*y + beta*x*y*y-y**3
    assert cancel(prod(x-t*y for t in orbit) - f) == 0
    assert cancel(2*f - (x-y)*(2*x+y)*(x+2*y) + (alpha-beta)*x*y*(x+y)) == 0
    l, s = x-w*y, x+y+z
    assert cancel(-(1+w)*(y-orbit[1]*z) - (l-s)) == 0
    assert cancel(w*(z-orbit[2]*x) - (l+w*s)) == 0
    def r(m,n):
        return (m-n)*(2*m+n)*(m+2*n)/(m*n*(m+n))
    assert cancel(r(y,z)-r(x,y)-2*s*(x*y+y*z+z*x)*(y*y-x*z)/
                  (x*y*z*(x+y)*(y+z))) == 0
    vdm = (x-y)*(y-z)*(z-x)
    ratio = cancel((r(x,y)+r(y,z)+r(z,x))/vdm)
    assert cancel(ratio.subs(z,-x-y) + 3/(x*y*(x+y))) == 0


def valuation(a, p, bound):
    a = int(a)
    if a == 0:
        return bound
    v = 0
    while v < bound and a % p == 0:
        a //= p
        v += 1
    return v


def ray_columns(p, a, b, c, precision):
    """log(Y_i/Y_c)/d via 2*atanh, retaining all relevant denominators."""
    work = precision + 3
    modulus = p ** work
    ring = fmpz_mod_poly_ctx(modulus)
    f = ring([int(u) for u in invariant(p)[1]])
    disc = ring([-27, 4])
    def form(x, y):
        return (x-y)*(2*x+y)*(x+2*y), x*y*(x+y)

    base_x, base_y = form(a, b)
    columns = []
    for x, y in [form(b, c), form(c, a)]:
        den = (ring([x*base_x]) - disc*(y*base_y)) % f
        num = x*base_y - base_x*y
        assert num % p == 0
        d0 = nmod_poly([int(v) for v in den], p)
        f0 = nmod_poly([int(v) for v in f], p)
        gg, inverse, _ = d0.xgcd(f0)
        assert gg == 1
        inverse = ring([int(v) for v in inverse])
        correct = 1
        while correct < work:
            inverse = inverse * (2 - den*inverse) % f
            correct *= 2
        slope = inverse * num % f
        power = slope
        ratio = disc * slope * slope % f
        value = ring([])
        for n in range(1, 2 * work + 1, 2):
            vp = valuation(n, p, work)
            unit = n // p ** vp
            assert all(int(t) % p**vp == 0 for t in power)
            term = ring([int(t) // p**vp for t in power])
            value += term * (2 * pow(unit, -1, modulus))
            power = power * ratio % f
        columns.append([int(value[j]) % p**precision for j in range(f.degree())])
    return columns


def smith_pair(columns, p, precision):
    first, second = columns
    low = min(valuation(t, p, precision) for t in first + second)
    area = min(valuation(first[i]*second[j]-first[j]*second[i], p, precision)
               for i, j in combinations(range(len(first)), 2))
    assert area < precision
    return low, area-low


def predicted_first_exponents(p, a, b, c):
    from fractions import Fraction
    def r(x, y):
        return Fraction((x-y)*(2*x+y)*(x+2*y), x*y*(x+y))
    xx = [r(b, c), r(c, a), r(a, b)]
    assert len(set(xx)) == 3 and all(xx)
    aa, bb, cc = [valuation((xx[i]-xx[j]).numerator,p,80)
                  for i,j in [(0,2),(1,2),(0,1)]]
    extra = valuation((a-b)*(b-c)*(c-a),p,80) if xx[2].numerator % p == 0 else 0
    return min(aa,bb), max(aa,bb)+cc+extra


def ideal_depths():
    # Actual simple local Fermat points from the preceding manuscript.
    from verify_non_cubic_kummer_branches import homogeneous_pullback, lift_simple
    p = 37
    f = homogeneous_pullback(invariant(p)[1])
    for q, w, t, zeta in [(17317, 5295, 26, 11220), (640249, 97030, 23, 367739)]:
        modulus = q**6
        root = lift_simple(w, q, 6, f, f.derivative())
        a, b = root+q**4, 1
        c = lift_simple((-pow(zeta,t,q)*(1+w)) % q, q, 6,
                        lambda x: x**p+a**p+1, lambda x: p*x**(p-1))
        assert (a**p+b**p+c**p) % modulus == 0
        l, s = a-root*b, a+b+c
        vals = [gcd(v,modulus) for v in [l,l-s,l+root*s]]
        assert vals == [q**4, 1, 1]
        # Force a common zero-phase factor by selecting the lift near -1-w.
        c = lift_simple(-1-w, q, 6, lambda x: x**p+a**p+1, lambda x:p*x**(p-1))
        s = a+b+c
        vals = [gcd(v,modulus) for v in [l,l-s,l+root*s]]
        assert all(gcd(x,y)==gcd(gcd(l,s),modulus) for x,y in combinations(vals,2))
        assert gcd(gcd(l,s),modulus) == q**4


def signed_branch_range():
    certificates = {}
    for p in primerange(29,258):
        nu, f = invariant(p)
        if f.factor()[1] != [(f,1)]:
            continue
        mass = (2**(p-1)-1)//(p*3**nu)
        coeffs = [int(x) for x in f]
        fp = nmod_poly(coeffs,p)
        if mass % p == 0 or fp.gcd(fp.derivative()) != 1:
            continue
        for ell in primerange(3,5000):
            if valuation(mass,ell,p) % 2 == 0:
                continue
            reduced = nmod_poly(coeffs,ell)
            if reduced.gcd(reduced.derivative()) == 1:
                k = f.degree()
                certificates[p] = (ell,k,(k+1)*((p-1)//2)+k)
                break
    print('square-class and ramification certificates:',len(certificates))
    print('exponents:',list(certificates))
    print('selected (auxiliary prime, invariant degree, rank):',
          {p:certificates[p] for p in [37,67,157,257] if p in certificates})
    assert certificates[37][-1] == 113


def actual_p_adic_inputs():
    from verify_non_cubic_kummer_branches import lift_simple
    p = 37
    for h in [2,4]:
        c, step, depth = p**h, p**(p*h-1), 5*h+4
        def defect(t):
            raw = 1+(-1+step*t)**p+c**p
            assert raw % c**p == 0
            return raw // c**p
        t = lift_simple(-1,p,depth,defect,lambda t: (-1+step*t)**(p-1))
        b = -1+step*t
        assert defect(t) % p**depth == 0
        assert all(pow(x,p-1,p*p) == 1 for x in (1+c,b+c,t))
        assert smith_pair(ray_columns(p,1,b,c,depth),p,depth) == (h,4*h)
    depth = 62
    w0 = next(r for r in range(p) if (r*r+r+1)%p == 0)
    w = lift_simple(w0,p,depth+2,lambda x:x*x+x+1,lambda x:2*x+1)
    b, c0 = w+p**2, -1-w
    def defect(z):
        return (1+b**p+(c0+p*z)**p)//(p*p)
    initial = -defect(0)*pow(c0,-(p-1),p)%p
    z = lift_simple(initial,p,depth,defect,lambda t:(c0+p*t)**(p-1))
    c = c0+p*z
    assert (1+b**p+c**p)%p**depth == 0
    assert all(pow(x,p-1,p*p)==1 for x in (1+b,1+c,b+c))
    result = smith_pair(ray_columns(p,1,b,c,depth),p,depth)
    assert result == predicted_first_exponents(p,1,b,c)
    print('liftable p-adic Fermat inputs with three side roots: first case',result,
          'second case h=2,4')


def main():
    cubic_identities()
    ideal_depths()
    actual_p_adic_inputs()
    p = 37
    for h in range(1, 9):
        a, c = 2, 3*p**h
        b = -a + 7*p**(p*h-1)
        bounds = 5*h + 3
        assert smith_pair(ray_columns(p,a,b,c,bounds), p,bounds) == (h,4*h)
    print('second case local expansions: h=1..8, Smith exponents (h,4h)')
    for a, s in [(3,p**3), (1+p**2, p**5), (1+p**3, p**3*8)]:
        b, c = 1, s-a-1
        result = smith_pair(ray_columns(p,a,b,c,34),p,34)
        assert predicted_first_exponents(p,a,b,c) == result
        print('first case Smith exponents:',result)
    for residue in range(1,p-1):
        a = residue + p*p
        b, c = 1, p**4-a-1
        assert predicted_first_exponents(p,a,b,c) == smith_pair(ray_columns(p,a,b,c,38),p,38)
    h = invariant(p)[1]
    assert h.factor()[1] == [(h,1)]
    for ell in [5,37]:
        f = nmod_poly([int(t) for t in h],ell)
        assert f.gcd(f.derivative())==1
        if ell == 37:
            assert f.factor()[1] == [(f,1)]
    assert ((2**36-1)//(37*9)) % 25 == 20
    print('degree-five packet, 5-independent square classes; common ideal depths verified')
    signed_branch_range()


if __name__ == '__main__':
    main()
