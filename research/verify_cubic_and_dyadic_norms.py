"""Cubic residue tests, small prime fields and the dyadic Zech-logarithm identities."""

from math import comb, gcd
from sympy import isprime, n_order
from flint import fq_default_ctx
from verify_real_norm_conjugate_sieve import spectrum, dot, inverse
from itertools import combinations


class SymbolField:
    def __init__(self,p,ell):
        assert isprime(p) and isprime(ell)
        self.p, self.ell = p,ell
        self.f = int(n_order(ell,p))
        self.field = fq_default_ctx(ell,self.f,'w')
        self.e = (ell**self.f-1)//p
        self.xi = next(v for j in range(ell) if (v := (self.field.gen()+j)**self.e) != 1)
        self.roots = [self.field.one()]
        for i in range(1,p):
            self.roots.append(self.roots[-1]*self.xi)
        self.logs = {self.encode(x):i for i,x in enumerate(self.roots)}
        self.values = [0]+[self.symbol(1-x) for x in self.roots[1:]]

    def encode(self,x):
        a = 0
        for v in reversed(x.to_list()):
            a = self.ell*a+int(v)
        return a

    def symbol(self,x):
        return self.logs[self.encode(x**self.e)]

    def unit(self,j):
        return sum(pow(i,-j,self.p)*self.values[i] for i in range(1,self.p)) % self.p

    def start(self,weights):
        p, ell = self.p,self.ell
        exps = [0]+weights
        chars = lambda i: [pow(i,k,p) for k in exps]
        for ids in combinations(range(1,2*len(exps)+3),len(exps)):
            matrix = inverse([chars(i) for i in ids],p)
            if matrix:
                break
        assert matrix
        points = {}
        def at(i,t):
            if i not in points:
                points[i] = ((1-self.roots[i])*(1-self.roots[-i]))**(-1)
            return self.symbol(points[i]-t)
        theta = {r*pow((r+1)**2,-1,ell) % ell for r in range(ell-1)}
        last = 0
        for t in theta:
            vals = [at(i,t) for i in ids]
            coeff = [dot(row,vals,p) for row in matrix]
            for i in range(1,(p+1)//2):
                if i not in ids and at(i,t) != dot(chars(i),coeff,p):
                    last = max(i,last)
                    break
            else:
                raise AssertionError((p,ell,t))
        return len(theta),last


def cubic(p,ell):
    loc = SymbolField(p,ell)
    assert loc.f == 3
    weights = spectrum(p)
    target = [k for k in weights if k%3==1]
    symbols = [loc.unit(k) for k in target]
    h = gcd(p-1,*(k-target[0] for k in target))
    j = next(w for w in range(4,p-1,6) if (w-target[0])%h and loc.unit(w))
    assert all(symbols) and any(k>=10 for k in target)
    print(p,ell,"J",weights,"target",target,"logs",symbols,"h",h,
          "outside",(j,loc.unit(j)),"top",loc.unit(p-3),"initial",loc.start(target),
          "Fermat quotient",(pow(2,p-1,p*p)-1)//p,flush=True)
    assert pow(2,p-1,p*p) != 1
    if p==67:
        from sympy import primitive_root
        b = pow(int(primitive_root(p)),(p-1)//h,p)
        def rows(b):
            return [[(loc.values[b*(i-a) % p]+loc.values[b*(i+a) % p]
                      -2*loc.values[b*i % p]) % p if a != i else None
                     for i in range(1,(p+1)//2)] for a in range((p+1)//2)]
        # Two conjugate rows must differ by a constant after the character scaling.
        count = 0
        for a,v in enumerate(rows(1)):
            if a==0:
                continue
            for w in rows(b):
                vals = {(t-s*pow(b,target[0],p)) % p for s,t in zip(v,w)
                        if s is not None and t is not None}
                count += len(vals)<=1
        assert count==0
        print("67: no nonhigh pair even with both singular tags omitted")


def multiplier(d,j,p):
    x,y = pow(2,j,p),pow(3,j,p)
    return {0:-2,1:0,2:2*x-4,3:y-3,4:x*x-x-2,6:x*y-x-y-1}[d] % p


def small_characteristic(p,ell):
    loc = SymbolField(p,ell)
    targets = [k for k in spectrum(p) if (k-1)%loc.f==0]
    orders = {0} | {int(n_order(v,ell)) for v in range(1,ell) if v != 1}
    witnesses = {}
    for d in sorted(orders):
        j = next(k for k in range(loc.f+1,p-1,2*loc.f)
                 if k not in targets and multiplier(d,k,p) and loc.unit(k))
        witnesses[d] = (j,loc.unit(j),multiplier(d,j,p))
    # Direct comparison for every rational projective r on every conjugate tag.
    for r in [None]+list(range(ell)):
        d = 0 if r in (None,0) else int(n_order(-r % ell,ell))
        if d==1:
            continue
        j,unit,c = witnesses[d]
        total = 0
        for i in range(1,p):
            x,y = loc.roots[i],loc.roots[-i]
            numerator = loc.field.one() if r is None else (r+x)*(r+y)
            value = loc.symbol(numerator/((1-x)*(1-y)))
            total += pow(i,-j,p)*value
        assert total % p == c*unit % p
    print("small characteristic",p,ell,"f",loc.f,"witnesses",witnesses,flush=True)


def mersenne(p,irregular):
    f = (p+1).bit_length()-1
    assert isprime(p) and 2**f==p+1
    modulus = sum(int(c)<<j for j,c in enumerate(fq_default_ctx(2,f,'w').modulus().coeffs()))
    logs = [-1]*(p+1)
    roots = []
    v = 1
    for i in range(p):
        roots.append(v)
        logs[v] = i
        v <<= 1
        if v & (1<<f):
            v ^= modulus
    assert v==1 and min(logs[1:])==0
    values = [logs[1^v] for v in roots]
    # Evaluate all Fourier coefficients using one multiplicative transform via convolution.
    from sympy import primitive_root
    from flint import nmod_poly
    n = p-1
    gamma = int(primitive_root(p))
    arr = []
    for t in range(n):
        i = pow(gamma,t,p)
        arr.append((values[i]-i*pow(2,-1,p)) % p)
    # Chirp factors use t(t-1)/2, so no 2n-th root is required.
    pos = lambda t: t*(t-1)//2
    left = [v*pow(gamma,pos(t),p) % p for t,v in enumerate(arr)]
    right = nmod_poly([pow(gamma,-pos(t),p) for t in range(2*n-1)],p)
    # Reverse the first factor to read the correlation at indices n-1+j.
    prod = nmod_poly(left[::-1],p)*right
    coeff = {j:(-int(prod[n-1+j])*pow(gamma,pos(j),p)) % p for j in range(f+1,n,2*f)}
    coeff = {j:c for j,c in coeff.items() if c}
    assert all(sum(c*pow(i,j,p) for j,c in coeff.items()) % p ==
               (values[i]-i*pow(2,-1,p)) % p for i in (1,2,3,7) if i<p)
    assert gcd(n,*(j-1 for j in coeff))==f
    assert sum((1-comb(j,2))*c*coeff.get(n+2-j,0) for j,c in coeff.items()) % p == pow(4,-1,p)
    if p>=31:
        assert len(coeff)>=2
    assert (p+1)//2 in coeff and (p+1)//2 not in irregular
    reg = [j for j in coeff if j not in irregular]
    print("Mersenne",p,"nonzero weights",len(coeff),"first regular",reg[:1],
          "complementary ordered pairs",sum(n+2-j in coeff for j in coeff),flush=True)


if __name__ == "__main__":
    for args in [(67,29),(307,17),(463,947),(1297,8147),(13411,55619),(16843,56951),(631,43)]:
        cubic(*args)
    for args in [(631,2),(683,3),(19531,5),(3083,7)]:
        small_characteristic(*args)
    for p in (7,31,127,8191,131071,524287):
        mersenne(p,spectrum(p))
