"""Exact congruences on the auxiliary curve where S and Delta are both powers."""

from math import gcd

from flint import fmpz_poly
from sympy import primerange

from verify_second_case_central_root_height_from_marked_high_primes import principal_root, root_labels


def homogeneous_phi(x, y, p, modulus):
    return sum(pow(x,p-1-i,modulus)*pow(y,i,modulus) for i in range(p)) % modulus


def normalization(p, q, depth, x, den):
    modulus = q**depth
    s = (pow(x,p,modulus) + pow(2*p,p-1,modulus)*pow(den,p,modulus)) % modulus
    t = pow(2*p,p-1,modulus)*pow(den,p,modulus) % modulus
    delta = (2*pow(t,p,modulus)-pow(s,p,modulus)) % modulus
    raw = homogeneous_phi(x,2*den,p,p*modulus)
    assert raw%p == 0 or q != p
    fac = raw//p if q == p else raw*pow(p,-1,modulus)%modulus
    assert fac%q
    after = homogeneous_phi(fac*x,fac*2*den,p,p*modulus)
    after = after//p if q == p else after*pow(p,-1,modulus)%modulus
    assert (after-pow(fac,p,modulus))%modulus == 0
    return s, delta


def split_places():
    cases = 0
    for p,q in ((7,29),(7,43),(11,23),(13,53),(17,103)):
        for w in (1,2):
            depth = 8+w
            mod = q**depth
            u = q**w
            b = -principal_root(1+pow(u,p,mod),p,q,depth)
            m = principal_root(1+u,p,q,depth)
            v0 = -principal_root((-b-u)%mod,p,q,depth)
            big_u = principal_root(homogeneous_phi(1,-b,p,mod)*pow(p,-1,mod)%mod,p,q,depth)
            labels = root_labels(p,q,depth)
            for eps in labels[1:]:
                v = v0*eps%mod
                for rho in labels:
                    n_unit = -pow(rho*big_u,-1,mod)%mod
                    assert (pow(n_unit*u,p,mod)-p*(1+b))%mod == 0
                    x = -p*(m+v)*pow(n_unit,-1,mod)%mod
                    s,d = normalization(p,q,depth,x,u)
                    for target, initial in ((s,x),(d,-pow(x,p,mod))):
                        ratio = target*pow(pow(initial,p,mod),-1,mod)%mod
                        z = initial*principal_root(ratio,p,q,depth)
                        assert pow(z,p,mod) == target
                    cases += 1
    return cases


def remaining_odd_places():
    cases = 0
    nonunit_quadratic = []
    for p in (7,11,13,17):
        for r in primerange(3,181):
            if r == p or (r-1)%p == 0:
                continue
            def get(depth, j):
                mod = r**depth
                root_exponent = pow(p,-1,(r-1)*r**(depth-1))
                root = lambda z: pow(z,root_exponent,mod)
                a, b = 1+r**j, 1-r**j
                c = root(-pow(a,p,mod)-pow(b,p,mod))
                m,v,n = root(a+c),root(b+c),root(p*(a+b))
                assert gcd(m*v*n*c,r)==1
                x = -p*(m+v)*pow(n,-1,mod)%mod
                s,d = normalization(p,r,depth,x,1)
                assert pow(root(s),p,mod) == s
                return d
            # Compute the valuation of the exact quadratic leading coefficient locally,
            # allowing an exceptional prime to divide it; then choose an admissible ray.
            j0 = 7
            depth = 2*j0+9
            d = get(depth,j0)
            assert d != 0 and d % r**(2*j0) == 0
            lead = d//r**(2*j0)
            valuation = 0
            while lead%r == 0:
                lead //= r
                valuation += 1
            if valuation:
                nonunit_quadratic.append((p,r,valuation))
            j = j0 + ((-valuation*pow(2,-1,p)-j0)%p)
            order = 2*j+valuation
            depth = order+5
            d = get(depth,j)
            assert order%p == 0 and d%r**order == 0 and (d//r**order)%r
            root = pow(d//r**order,pow(p,-1,(r-1)*r**4),r**5)
            assert pow(root*r**(order//p),p,r**depth) == d
            cases += 1
    return cases, nonunit_quadratic


def wild_and_two():
    for p in (7,11,13,17):
        for h in (3,4):
            depth = 4*h+5
            mod = p**depth
            c = p**h
            z = principal_root(1+pow(c,p,mod),p,p,depth)
            m = principal_root(1+c,p,p,depth)
            v = -principal_root((z-c)%mod,p,p,depth)
            raw = homogeneous_phi(1,z,p,p*mod)
            u = principal_root(raw//p,p,p,depth)
            n = -c*pow(u,-1,mod)%mod
            target_depth = depth-h-1
            target = p**target_depth
            x = ((-p*(m+v)%mod)//c)*pow(n//c,-1,target)%target
            assert (x-2)%p**(2*h-2)==0
            s,d = normalization(p,p,target_depth,x,1)
            for value,unit in ((s,x),(d,-s)):
                ratio = value*pow(pow(unit,p,target),-1,target)%target
                assert ratio%(p*p)==1
                root = unit*principal_root(ratio,p,p,target_depth)
                assert pow(root,p,target)==value
        mod = 2**(p+10)
        root_exp = pow(p,-1,mod//2)
        for j in (1,2):
            a = 2**j
            large = 2**(j*p+p+10)
            big_root = pow(1+pow(a,p,large),pow(p,-1,large//2),large)
            normalized_v = ((1-big_root)//a**p)%mod
            assert normalized_v%2
            v = a*pow(normalized_v,root_exp,mod)
            n = pow(p*(a-big_root),root_exp,mod)
            m = pow(1+a,root_exp,mod)
            x = -p*(m+v)*pow(n,-1,mod)%mod
            s,d = normalization(p,2,p+10,x,1)
            assert all(w%2 and pow(pow(w,root_exp,mod),p,mod)==w for w in (s,d))


def depth_and_bernoulli_support():
    for p in [*primerange(7,300),1093,3511]:
        b = 1
        while pow(2,p-1,p**(b+1)) == 1:
            b += 1
        if p in (1093,3511):
            assert b == 2
        h = b+2
        depth = b+4
        mod = p**depth
        t = pow(2*p,p-1,mod)
        for coefficient in (1,2,p-1):
            x = 1+coefficient*p**(2*h-2)
            s = (pow(2*x,p,mod)+t)%mod
            d = (2*pow(t,p,mod)-pow(s,p,mod))%mod
            for value, exact in ((s,b+1),(d,b+2)):
                assert pow(value,p-1,p**exact)==1
                assert pow(value,p-1,p**(exact+1))!=1
        assert ((pow(p,p-1,9)+2)%9==0) == (p%9==2)


def eisenstein_and_high_marks():
    x = fmpz_poly([0,1])
    for p in (7,11,13,17,19):
        plus, minus = (1+x)**p, (1-x)**p
        i = (plus+minus)//2
        o = (plus-minus)//2
        polynomial = (1+o)**p+(1-o)**p+(i-1)**p
        assert polynomial.degree() == p*(p-1) and polynomial[0] == 2
        assert polynomial[polynomial.degree()] == 2*p+p**p
        assert all(polynomial[j]%p==0 for j in range(1,polynomial.degree()+1))
        assert polynomial.gcd(polynomial.derivative()).degree() == 0
    for p,q in ((7,29),(7,197),(11,23)):
        depth = 5
        mod = q**depth
        eps, rho = root_labels(p,q,depth)[1:3]
        for w in (1,p,p*p):
            c = pow(q,w,mod)*(p*rho*(1-eps)%q)%mod
            b = -principal_root(1+pow(c,p,mod),p,q,depth)
            big_u = principal_root(homogeneous_phi(1,-b,p,mod)*pow(p,-1,mod)%mod,p,q,depth)
            m = principal_root(1+c,p,q,depth)
            v = -eps*principal_root((-b-c)%mod,p,q,depth)
            x = p*(m+v)*rho*big_u*pow((p*rho*(1-eps))%q,-1,mod)%mod
            assert x%q == 1
            s,d = normalization(p,q,depth,x,pow(q,w,mod))
            for i in (1,2,3):
                for value, sign in ((s,1),(d,-1)):
                    unit_root = pow(sign*value,pow(p**i,-1,q**(depth-1)),mod)
                    assert pow(sign*unit_root,p**i,mod) == value


if __name__ == "__main__":
    print("D marks checked:", split_places())
    print("odd non-split places and exceptional quadratic coefficients:", remaining_odd_places())
    wild_and_two()
    depth_and_bernoulli_support()
    eisenstein_and_high_marks()
    print("wild p and 2-adic odd-c neighborhoods checked")
