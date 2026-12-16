"""Compare fixed-field traces with residue fields and odd moments with exact logarithm truncations."""

from math import prod
from flint import fmpq, fmpq_poly, fmpz, fmpz_mod_poly_ctx
from sympy import divisors, factorint, n_order, primerange, primitive_root, sqrt_mod

from verify_fixed_cyclotomic_norm_powers import first_case_local_point, upper_symbol_at_prime


def strip_p(n, p):
    assert n
    order = 0
    while n % p == 0:
        order += 1
        n //= p
    return order, n


def fixed_field_values(p, b, t, u, v, indices):
    N, step = p**b, p**(b-1)
    precision = t + b
    modulus = p**precision
    ring = fmpz_mod_poly_ctx(modulus)
    x = ring([0, 1])
    phi = sum((x**(i*step) for i in range(p)), ring([0]))
    over_pi = ring([sum(i*step > m for i in range(1, p)) for m in range(phi.degree())])
    assert (1-x) * over_pi % phi == p
    H, leading = strip_p(u+v, p)
    assert H >= 2
    base = leading * pow(v, -1, modulus) * over_pi % phi
    logarithm, power = ring([0]), ring([1])
    # For larger n, n(H-1)-v_p(n) >= n/2 >= precision.
    for n in range(1, 2*precision):
        power = power * base % phi
        den_order, den_unit = strip_p(n, p)
        exponent = n*(H-1) - den_order
        if exponent < precision:
            logarithm -= p**exponent * pow(den_unit, -1, modulus) * power

    def A(j):
        root = x.pow_mod(j % N, phi)
        inverse = sum(((-1)**m * x.pow_mod((m*j) % N, phi) for m in range(N)),
                      ring([0])) * pow(2, -1, modulus) % phi
        assert (1 + root) * inverse % phi == 1
        return j * (root - 1) * inverse % phi

    d = phi.degree()
    results = {}
    for j in indices:
        kernel = A(j) if b == 1 else A((1+p)*j) - A(j)
        value = logarithm * kernel % phi
        tr = (d*int(value[0]) - step*sum(int(value[m]) for m in range(step, d, step))) % modulus
        assert tr % N == 0
        results[j] = tr // N
    return results


def check_trace(p, b, t, u, v):
    N, step = p**b, p**(b-1)
    norm = sum((-u)**(i*step) * v**((p-1-i)*step) for i in range(p))
    assert norm % p == 0 and norm % (p*p)
    factors = fmpz(norm//p).factor()
    assert prod(q**w for q, w in factors) == norm//p
    assert all(q.is_prime() for q, w in factors)
    indices = sorted({1, 2, p-1, 1+p, N+1, 2*N+1})
    total = dict.fromkeys(indices, 0)
    for prime, w in factors:
        q = int(prime)
        z = -u * pow(v, -1, q) % q
        assert pow(z, N, q) == 1 and pow(z, step, q) != 1
        row, _ = upper_symbol_at_prime(p, t, q, z, indices, base_layer=b)
        for j, value in row.items():
            total[j] = (total[j] + int(w)*value) % (p**t)
    assert fixed_field_values(p, b, t, u, v, indices) == total, (p,b,t,u,v,total)
    assert any(total.values())
    return [(int(q),int(w)) for q,w in factors], total[1]


def check_moments(p, b, k):
    step = p**(b-1)
    d = step*(p-1)
    x = fmpq_poly([0, 1])
    phi_x = sum(((x-1)**(i*step) * (x+1)**(d-i*step) for i in range(p)),
                fmpq_poly([0])) / p
    assert phi_x.degree() == d and phi_x[d] == 1 and not any(phi_x[1+i] for i in range(0,d,2))
    # u=p^k-1, v=1.  Expand log(1-(p^k/2)(1+X)) independently of atanh.
    Y = (1+x) * fmpq(p**k,2)
    power, logarithm = fmpq_poly([1]), fmpq_poly([0])
    cut = 2*d+8
    for n in range(1, cut+1):
        power = power * Y % phi_x
        logarithm -= power / n
    # All later coefficients have valuation >= n(k-1/d)-v_p(n) > (d-1)k.
    assert fmpq(cut,1) * (k-fmpq(1,d)-fmpq(1,2)) > (d-1)*k
    Z = fmpq(p**k, p**k-2)
    for l in range(1,d,2):
        quotient = logarithm[l]*l / Z**l
        assert int(quotient.denominator) % p and (int(quotient.numerator)-int(quotient.denominator))%p == 0
    return d//2


def sixth_root_digits(bound):
    distribution = {}
    exceptions = []
    for p in primerange(11, bound+1):
        if p % 6 != 1:
            continue
        p = int(p)
        root = (1 + int(sqrt_mod(-3,p)))*pow(2,-1,p) % p
        # theta^p=theta mod p^3, and theta^2-theta+1=0.
        modulus = p**3
        theta = pow(root,p*p,modulus)
        assert (theta*theta-theta+1) % modulus == 0
        # omega(n)^(-1) ≡ (n^(-1))^(p^2) (mod p^3); pair n and p-n.
        powers = [pow(theta,j,modulus) for j in range(6)]
        value = sum(pow(n,-p*p,modulus) * (powers[n%6]-powers[(p-n)%6])
                    for n in range(1,(p+1)//2)) % modulus
        digits = strip_p(value,p)[0] if value else 3
        assert digits >= 1
        def fermat_depth(base):
            difference = pow(base,p-1,p**4)-1
            return strip_p(difference,p)[0] if difference else 4
        assert digits == min(3, fermat_depth(2)+fermat_depth(3)-1)
        distribution[digits] = distribution.get(digits,0)+1
        if digits >= 2:
            exceptions.append((p,digits))
    return distribution, exceptions


def check_three_deviations(p):
    coordinates = first_case_local_point(p)
    s = sum(coordinates)
    H, _ = strip_p(s,p)
    precision = 2*H+2
    modulus = p**precision
    ring = fmpz_mod_poly_ctx(modulus)
    phi = ring([1]*p)
    x = ring([0,1])
    e = p-1
    character = [0]+[pow(n,-p**(precision-1),modulus) for n in range(1,p)]
    def L(z):
        return sum(c*pow(z,n,modulus) for n,c in enumerate(character))%modulus
    observed = []
    for row in range(3):
        j,k = coordinates[(row+1)%3],coordinates[(row+2)%3]
        r = -j*pow(k,-1,modulus)%modulus
        theta = pow(r,p**(precision-1),modulus)
        d, _ = strip_p((r-theta)%modulus,p)
        assert (theta**2-theta+1)%modulus == 0 and 2*d == H
        B = (j-k)*pow(j*k,-1,modulus)%modulus
        t = s*B*pow(1-s*pow(j,-1,modulus),-1,modulus)%modulus
        end = r*pow(1-t,-1,modulus)%modulus
        inv = ring([pow(r,n,modulus) for n in range(p)])*pow(k*(1-pow(r,p,modulus)),-1,modulus)%phi
        F = (1+x)*inv%phi
        assert F*(k+j*x)%phi == 1+x
        # Terms of degree >=3 in log(1-sF) are zero at this precision (H>=4).
        log_ratio = (-s*F - s*s*pow(2,-1,modulus)*(F*F%phi))%phi
        measured = sum(int(log_ratio[n])*character[n] for n in range(1,p-1))*pow(e,-1,modulus)%modulus
        f = L(r)*pow(r*(1-pow(r,p,modulus)),-1,modulus)%modulus
        assert (e*measured + (end-r)*f)%p**(2*H+1) == 0
        value = L(theta)
        c = strip_p(value,p)[0]
        derivative = sum(n*character[n]*pow(theta,n-1,modulus) for n in range(1,p))%modulus
        d1 = strip_p(derivative,p)[0] if derivative else precision
        observed.append(strip_p(measured,p)[0] if measured else precision)
    assert min(observed) == H+min(c,d+d1,2*d)
    return H,observed


def check_order_sums(p):
    # Compute each primitive-order sum from its individual L-values before using (19).
    accuracy = 4
    modulus = p**accuracy
    lift = p**(accuracy-1)
    coefficients = [0]+[pow(n,-lift,modulus) for n in range(1,p)]
    extra = p*modulus
    numerator = -sum(n*pow(n,-p**accuracy,extra) for n in range(1,p))%extra
    assert numerator%p
    for m in divisors(p-1)[1:]:
        m = int(m)
        observed = 0
        for a in range(1,p):
            if n_order(a,p)!=m:
                continue
            z = pow(a,lift,modulus)
            L = 0
            for c in reversed(coefficients):
                L = (L*z+c)%modulus
            observed += L*pow(1-z,-1,modulus)
        rhs = numerator
        for ell,exponent in factorint(m).items():
            unit = ell*pow(ell,-p**accuracy,extra)%extra
            rhs = rhs*pow(unit,exponent-1,extra)*(unit-1)%extra
        assert rhs%p==0 and observed%modulus==rhs//p
    return len(divisors(p-1))-1


def check_degenerate_deviation(p, order):
    # A local Fermat triple in an order-2 or order-4 disk where H=1.
    t0,precision = 4,10
    modulus = p**precision
    root = pow(int(primitive_root(p)),(p-1)//order,p)
    theta = pow(root,p**(precision+1),p**(precision+2))
    r = theta+p**t0
    i = (r-1)%p
    for n in range(1,precision+1):
        m = p**(n+2)
        residue = (pow(r,p,m)-1-pow(i,p,m))%m
        assert residue%p**(n+1)==0
        i += (residue//p**(n+1))*p**n
    assert (pow(i,p,modulus)+1-pow(r,p,modulus))%modulus==0
    s = i-r+1
    assert strip_p(s,p)[0]==1 and theta%p!=1
    ring = fmpz_mod_poly_ctx(modulus)
    phi = ring([1]*p)
    x = ring([0,1])
    coeff = [0]+[pow(n,-p**(precision-1),modulus) for n in range(1,p)]
    inv = ring([pow(r,n,modulus) for n in range(p)])*pow(1-pow(r,p,modulus),-1,modulus)%phi
    F = (1+x)*inv%phi
    assert F*(1-r*x)%phi==1+x
    power, value = ring([1]),0
    for h in range(1,precision):
        power = power*F%phi
        projected = sum(int(power[n])*coeff[n] for n in range(1,p-1))
        value -= pow(s,h,modulus)*pow(h*(p-1),-1,modulus)*projected
    measured = strip_p(value%modulus,p)[0]
    assert measured == (2+t0 if order==2 else 2)
    return measured


if __name__ == "__main__":
    for data in [(3,1,4,8,1),(5,1,3,23,2),(7,1,3,46,3),(11,1,2,118,3),
                 (3,2,4,7,2),(3,2,4,26,1),(5,2,3,24,1),(5,2,3,18,7)]:
        print("trace and all norm primes",data,check_trace(*data),flush=True)
    for p,b,k in [(5,1,2),(11,1,3),(13,1,2),(5,2,2),(7,2,3),(11,2,2),
                  (5,3,1),(5,4,1)]:
        print("odd moments",p,b,k,check_moments(p,b,k),flush=True)
    print("sixth roots through 10000",sixth_root_digits(10000),flush=True)
    for p in (13,19,31,37,43,1093,3511):
        print("three local ideal deviations",p,check_three_deviations(p),flush=True)
    for p in (11,13,31,37,97,157):
        print("all primitive orders",p,check_order_sums(p),flush=True)
    for p,m in [(1093,2),(1093,4),(3511,2)]:
        print("order disk, direct projected logarithm",p,m,check_degenerate_deviation(p,m),flush=True)
