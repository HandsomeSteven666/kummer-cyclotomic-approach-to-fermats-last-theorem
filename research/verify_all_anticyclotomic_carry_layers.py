"""Compare carry Frobenius in every cyclotomic component with Eisenstein ray logs."""

from math import gcd
from flint import nmod_poly
from sympy import isprime, primerange, primitive_root, n_order

from verify_anticyclotomic_endpoint import multiply, norm, oriented_generator, power


def ray_log(x, p, n):
    """(p-epsilon)*log(x/bar(x))/(p*(rho-bar(rho))) modulo p^n."""
    big = p**(2*n+4)
    target = p**(n+1)
    m0 = p - (1 if p % 3 == 1 else -1)
    ratio = multiply(multiply(x, x, big), (pow(norm(x), -1, big), 0), big)
    a, b = power(ratio, m0, big)
    z = ((a-1) % big, b)
    assert all(t % p == 0 for t in z)
    total = [0, 0]
    term = (1, 0)
    for k in range(1, 2*n+5):
        term = multiply(term, z, big)
        unit = k
        while unit % p == 0:
            unit //= p
        divisor = k//unit
        sign = 1 if k % 2 else -1
        for i in range(2):
            assert term[i] % divisor == 0
            total[i] = (total[i]+sign*(term[i]//divisor)*pow(unit,-1,target)) % target
    assert total[0] % p == 0 and (2*total[0]-total[1]) % target == 0
    return total[0]//p


def carry_symbol(p, n, q, rho):
    m = p**n
    sub = m//p
    # Work in F_q[X]/Phi_m, so the equality checks every choice of primitive root.
    phi = nmod_poly([int(i % sub == 0) for i in range(m-sub+1)], q)
    z = nmod_poly([0, 1], q)
    one = nmod_poly([1], q)
    eta = pow(rho, pow(p, n-1, 3), q)
    eta_bar = pow(eta, -1, q)
    num = den = mon = one
    for i in range(1, m):
        mon = mon*z % phi
        if i % p == 0:
            continue
        carry = q*pow(i,-1,m)//m
        num = num*((one+eta*mon).pow_mod(carry, phi)) % phi
        den = den*((one+eta_bar*mon).pow_mod(carry, phi)) % phi
    g, invden, _ = den.xgcd(phi)
    assert g == one
    ratio2 = ((num*invden) % phi).pow_mod(2,phi)
    value = one
    for k in range(m):
        if value == ratio2:
            return k*pow(2*q, -1, m) % m
        value = value*z % phi
    raise AssertionError("carry product is not a root of unity")


def transfer_symbol(p, n, q, rho):
    """Use one simple-unit residue symbol per prime in formula (6)."""
    m = p**n
    step = m//p
    phi = nmod_poly([int(i % step == 0) for i in range(m-step+1)], q)
    z = nmod_poly([0, 1], q)
    one = nmod_poly([1], q)
    eta = pow(rho, pow(p, n-1, 3), q)
    total = 0
    for component, multiplicity in phi.factor()[1]:
        assert multiplicity == 1
        degree = component.degree()
        assert degree == n_order(q, m)
        g, inverse, _ = (one+pow(eta,-1,q)*z).xgcd(component)
        assert g == one
        value = ((one+eta*z)*inverse % component).pow_mod((q**degree-1)//m, component)
        monomial = one
        for exponent in range(m):
            if monomial == value:
                total += exponent
                break
            monomial = monomial*z % component
        else:
            raise AssertionError("residue symbol outside mu_m")
    return total % m


def check_deep_split_primes():
    """Directly evaluate J_n in prime fields where all m-th roots are present."""
    for p, n in ((5,5),(5,6),(5,7),(7,4),(7,5)):
        m = p**n
        q = 3*m+1
        while not isprime(q):
            q += 3*m
        generator = int(primitive_root(q))
        rho = pow(generator,(q-1)//3,q)
        eta = pow(rho,pow(p,n-1,3),q)
        root = pow(generator,(q-1)//m,q)
        monomial = 1
        c = 1
        for i in range(1,m):
            monomial = monomial*root % q
            if i % p:
                c = c*pow(1+eta*monomial,pow(i,-1,m),q) % q
        radicand = c*c*pow(root,-(m-m//p),q) % q
        pi = oriented_generator(q,rho)
        expected = (-3 if p % 3 == 1 else 3)*ray_log(pi,p,n) % m
        assert pow(radicand,(q-1)//m,q) == pow(root,expected,q)
        print("direct split-prime symbol",p,n,q,expected)


def check_primes():
    total = 0
    blind = []
    for p, top in [(5,4),(7,3),(11,2),(13,2)]:
        previous = {}
        scalars = []
        for n in range(1,top+1):
            m = p**n
            scalar = None
            pairs = []
            bound = 55 if m>200 else 150
            for q in primerange(7, bound):
                if q % 3 != 1 or q == p:
                    continue
                rho = pow(int(primitive_root(q)), (q-1)//3, q)
                for r in (rho, pow(rho, -1, q)):
                    pi = oriented_generator(q,r)
                    value = carry_symbol(p,n,q,r)
                    logarithm = ray_log(pi,p,n)
                    if n>1:
                        assert value % (m//p) == previous[q,r]
                    previous[q,r] = value
                    if gcd(logarithm,p)==1 and scalar is None:
                        scalar = (value*pow(logarithm,-1,m)) % m
                    pairs.append((value,logarithm))
                    f = int(n_order(q,m))
                    if n>=2 and value and value % (m//p)==0 and f*value % m==0:
                        blind.append((p,n,q,r,f,value,logarithm))
            assert scalar == (-3 if p % 3==1 else 3) % m
            assert all((value-scalar*logarithm) % m==0 for value,logarithm in pairs)
            if scalars:
                assert scalar % (m//p) == scalars[-1]
            scalars.append(scalar)
            total += len(pairs)
        print("p",p,"compatible calibrations",scalars)
    print("oriented prime/level tests",total)
    print("ordinary base-change symbol zero with nonzero new digit:",blind[:8])
    return total,blind


if __name__=='__main__':
    check_primes()
    for p,n,q in ((5,2,7),(5,3,19),(7,2,13),(11,2,61),(13,2,61)):
        rho = pow(int(primitive_root(q)), (q-1)//3, q)
        for oriented_rho in (rho, pow(rho,-1,q)):
            s = transfer_symbol(p,n,q,oriented_rho)
            assert s == carry_symbol(p,n,q,oriented_rho)
            assert s == ((-3 if p % 3 == 1 else 3) *
                         ray_log(oriented_generator(q,oriented_rho),p,n)) % p**n
    print("independent transfer checks in factored residue algebras",10)
    check_deep_split_primes()
