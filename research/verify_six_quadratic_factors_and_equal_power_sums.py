"""Independent symbolic, tame-phase, and p-adic checks of the six-factor theorem."""

from itertools import combinations, product

import sympy as sp


def quadratic_identities():
    a = sp.symbols("a b c")
    s = sum(a)
    t = sum(v*v for v in a)
    P = sum(u*v for u,v in combinations(a,2))
    L, Q = [], []
    for i in range(3):
        u,v = a[(i+1)%3],a[(i+2)%3]
        L.append(a[i]**2-u*v)
        Q.append(u*u+u*v+v*v)
    for i in range(3):
        j,k = (i+1)%3,(i+2)%3
        assert sp.expand(L[i]+Q[i]-t) == 0
        assert sp.expand(L[i]-Q[j]+s*a[k]) == 0
        assert sp.expand(L[j]**2+L[j]*L[k]+L[k]**2-Q[i]*sum(L)) == 0
        assert sp.expand(sum(L)-(s*s-3*P)) == 0
        assert sp.expand((L[i]-Q[i])**2-(L[j]-Q[j])**2+4*s**2*(a[i]-a[j])*a[k]) == 0


def tame_planes():
    cases = 0
    for p in [5,7,11,13,17,19,23]:
        ell = next(q for q in sp.primerange(6*p,120*p) if (q-1) % (3*p) == 0)
        g = int(sp.primitive_root(ell))
        rho, xi = pow(g,(ell-1)//3,ell),pow(g,(ell-1)//p,ell)
        counts = [0]*6
        for h in range(p):
            for k in range(p):
                v = [pow(xi,h,ell),rho*pow(xi,k,ell) % ell,rho*rho % ell]
                hvals = [h,k,0]
                zeros = []
                for i in range(3):
                    j,r = (i+1)%3,(i+2)%3
                    u,w = v[j],v[r]
                    L = v[i]**2-u*w
                    Q = u*u+u*w+w*w
                    assert (L % ell == 0) == ((2*hvals[i]-hvals[j]-hvals[r]) % p == 0)
                    assert (Q % ell == 0) == ((hvals[j]-hvals[r]) % p == 0)
                    if L % ell == 0:
                        zeros.append(i)
                    if Q % ell == 0:
                        zeros.append(3+i)
                if h == k == 0:
                    assert len(zeros) == 6
                else:
                    assert len(zeros) <= 1
                    for z in zeros:
                        counts[z] += 1
                cases += 1
        assert counts == [p-1]*6
    return cases


def valuation(x,p):
    assert x
    e = 0
    while x % p == 0:
        e += 1
        x //= p
    return e


def principal_root(value,p,D,depth):
    n = p**D
    root = 1
    for digit in range(1,depth):
        modulus = p**(digit+D+1)
        residual = (value-pow(root,n,modulus)) % modulus
        assert residual % (modulus//p) == 0
        root += (residual//(modulus//p)*pow(root,1-n,p) % p)*p**digit
    assert (pow(root,n,p**(depth+D))-value) % p**(depth+D) == 0
    return root


def local_gaps():
    cases = 0
    for p in (11,13,17,19):
        for D in (1,2,3):
            for s in (D+2,D+4):
                for shift in (0,1,2):
                    a,b = 1,1+p**shift
                    c = p**s - a - b
                    v = [a,b,c]
                    P = a*b+b*c+c*a
                    assert P % p != 0
                    depth = 2*(s-D)+shift+3
                    modulus = p**(depth+D)
                    # Local normalization g=-P ensures all bases occur in 1+p^2.
                    scale = pow(-P,-1,modulus)
                    sums = []
                    for i in range(3):
                        j,k = (i+1)%3,(i+2)%3
                        x = principal_root((v[i]**2-v[j]*v[k])*scale % modulus,p,D,depth)
                        y = principal_root((v[j]**2+v[j]*v[k]+v[k]**2)*scale % modulus,p,D,depth)
                        sums.append(x+y)
                    for i,j in combinations(range(3),2):
                        assert valuation(sums[i]-sums[j],p) == 2*(s-D)+valuation(v[i]-v[j],p)
                        cases += 1
    return cases


def simultaneous_orders():
    for R in range(1,8):
        norms = [sum(abs(x) for x in vector) for vector in
                 product(range(-R,R+1),repeat=3)]
        assert sum(0 < w <= R for w in norms)//2 == sum(2*r*r+1 for r in range(1,R+1))
        assert sum(w for w in norms if w <= R)//2 == R*(R+1)*(R*(R+1)+1)//2
    cases = 0
    for n in (5,7,11,25,49):
        p = next(iter(sp.factorint(n)))
        ell = next(q for q in sp.primerange(n+1,50*n) if (q-1) % n == 0)
        mod = ell**3
        generator = pow(int(sp.primitive_root(ell)),ell**2*(ell-1)//n,mod)
        theta = [pow(generator,h,mod) for h in (1,2,p)]
        for i,w in enumerate(theta):
            y = i+1
            x = -y*w % mod
            assert (pow(x,n,mod)+pow(y,n,mod)) % mod == 0
            assert (pow(w,n//p,ell) == 1) == ((pow(x,n//p,mod)+pow(y,n//p,mod)) % mod == 0)
        for v in product(range(-2,3),repeat=3):
            value = 1
            for w,b in zip(theta,v):
                value = value*pow(w,b,mod) % mod
            assert (value % ell == 1) == (value == 1)
            cases += 1
    return cases


if __name__ == "__main__":
    quadratic_identities()
    print("Exact integer identities verified.")
    print("Tame phase vectors checked:",tame_planes())
    print("Independent local root-sum valuations checked:",local_gaps())
    print("Full tame-prime-power multiplicative relations checked:",simultaneous_orders())
