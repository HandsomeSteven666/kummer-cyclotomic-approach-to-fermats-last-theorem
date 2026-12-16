"""Verify the Fourier, quadratic lifting, and Lucas identities on arbitrary residues."""

from collections import Counter


def l1(x, p):
    return sum(pow(x, i, p)*pow(i, -1, p) for i in range(1, p)) % p


def half(x, p):
    return sum(pow(x, i, p)*pow(i, -1, p) for i in range(1, (p+1)//2)) % p


def finite_field_checks(p, counter):
    for x in range(1, p):
        for y in range(1, p):
            if p>19 and (x*y)%p not in (1,3,5):
                continue
            ps = [sum(pow(x, a, p)*pow(y, k*a%p, p)*pow(a, -1, p)
                      for a in range(1, p)) % p for k in range(1, p)]
            for m in range(p-1):
                left = sum(pow(k, (m-1)%(p-1), p)*c for k,c in enumerate(ps, 1)) % p
                right = (sum(pow(x,a,p)*pow(a,-m,p) for a in range(1,p)) *
                         sum(pow(y,b,p)*pow(b,m-1,p) for b in range(1,p))) % p
                assert left == right
                counter['Fourier coefficients'] += 1
            z=x*y*y % p
            assert ps[0]==l1(x*y % p,p)
            assert y*ps[1]%p==((y-1)*half(z,p)+l1(z,p))%p
            counter['first two multipliers'] += 2


def lift(x, p):
    return pow(x, p, p*p)


def quadratic_log_pair_zero(u, s, p):
    # Formal evaluation of L_1(h/u) in F_p[h]/(h^2-s), including split algebras.
    real = radical = 0
    power_real, power_radical = 1, 0
    ui = pow(u, -1, p)
    for j in range(1, p):
        power_real, power_radical = power_radical*s*ui%p, power_real*ui%p
        real = (real+power_real*pow(j,-1,p)) % p
        radical = (radical+power_radical*pow(j,-1,p)) % p
    return real==0 and radical==0


def lucas(n, coefficient, norm, modulus):
    previous, current = 0, 1
    for _ in range(n):
        previous, current = current, (coefficient*current-norm*previous) % modulus
    return previous


def quadratic_checks(p, counter):
    for u in range(1, p):
        for s in range(1, p):
            z = s*pow(u,-2,p)%p
            both_zero = quadratic_log_pair_zero(u,s,p)
            assert both_zero == (half(z,p)==0 and half(pow(z,-1,p),p)==0)
            counter['quadratic evaluations'] += 1
            if z==1:
                continue
            U, S = lift(u,p), lift(s,p)
            square = pow(s,(p-1)//2,p)==1
            order = p-1 if square else p+1
            norm = U*U-S
            lucas_zero = lucas(order, 2*U, norm, p*p)==0
            norm_is_teich = pow(norm,p-1,p*p)==1
            assert both_zero == (lucas_zero and norm_is_teich)
            counter['Lucas and norm checks'] += 1
            if both_zero:
                counter['simultaneous zero pairs'] += 1


def symmetric_checks(p, counter):
    for a in range(1,p):
        b, c = 1, -1-a
        q = a*a+a*b+b*b
        coordinates = (a,b,c)
        product = 1
        for i, u in enumerate(coordinates):
            v,w = coordinates[(i+1)%3], coordinates[(i+2)%3]
            assert u*u-v*w==q
            product *= u*u+v*w
        assert product==8*(a*b*c)**2-q**3
        counter['symmetric integer identities'] += 1


if __name__ == '__main__':
    counts = Counter()
    for prime in (7,11,13,17,19,23,29,37,43):
        finite_field_checks(prime, counts)
        quadratic_checks(prime, counts)
        symmetric_checks(prime, counts)
    for prime in (1093, 3511):
        # Nontrivial zero pairs in split and nonsplit quadratic algebras.
        s = -1
        sign = 1 if prime%4==1 else -1
        assert quadratic_log_pair_zero(1,s,prime)
        assert half(s,prime)==0
        assert pow(2, prime-1, prime*prime)==1
        assert lucas(prime-sign,2,2,prime*prime)==0
        counts['explicit nontrivial zero pairs'] += 1
    print(dict(counts))
