"""Verify the cyclic trace and labelled prime ideals with exact arithmetic."""

from itertools import combinations
from math import gcd, isqrt, prod

import sympy as sp


def check_trace():
    a, b, c, x = sp.symbols("a b c x")
    forward = (a+b*x)*(b+c*x)*(c+a*x)
    reverse = (b+a*x)*(c+b*x)*(a+c*x)
    delta = (a-b)*(b-c)*(a-c)
    assert sp.expand(forward-reverse-delta*x*(1-x)) == 0


def gamma_mod(a, b, c, root, modulus):
    return ((a+root*b)*(b+root*c)*(c+root*a)
            * pow(root*(1-root), -1, modulus)) % modulus


def lift_pth(value, seed, p, q, precision):
    root, modulus = seed, q
    for _ in range(1, precision):
        error = ((root**p-value)//modulus) % q
        correction = -error*pow(p*root**(p-1), -1, q) % q
        root += correction*modulus
        modulus *= q
    assert pow(root, p, modulus) == value % modulus
    return root


def check_marked_primes():
    p = 5
    count = singular = 0
    for omitted, q in ((0, 13451), (1, 13451), (2, 1151)):
        precision = p+1
        modulus = q**precision
        seed = pow(int(sp.primitive_root(q)), (q-1)//p, q)
        root = lift_pth(1, seed, p, q, precision)
        assert all(pow((1-pow(root,j,q))*pow(1-root,-1,q) % q, (q-1)//p, q) == 1
                   for j in range(1,p))
        for center in range(1,p):
            variable = lift_pth(-1-q**p, -pow(root,center,q) % q, p, q, precision)
            coordinates = [0]*3
            coordinates[omitted] = q
            coordinates[(omitted+1)%3] = variable
            coordinates[(omitted+2)%3] = 1
            assert sum(pow(v,p,modulus) for v in coordinates) % modulus == 0
            for j in range(1,p):
                value = gamma_mod(*coordinates, pow(root,j,modulus), modulus)
                if value % q == 0:
                    assert value % q**p == 0 and value // q**p
                    value //= q**p
                    singular += 1
                assert pow(value, (q-1)//p, q) == 1
                count += 1
    high = 0
    for q in (11,31,41):
        root = pow(int(sp.primitive_root(q)), (q-1)//p, q)
        for scale in {pow(x,p,q) for x in range(1,q)}:
            for a,b,c,expected in ((scale,-scale,0,-scale**3),
                                   (0,scale,-scale,-scale**3), (-scale,0,scale,-scale**3)):
                for j in range(1,p):
                    value = gamma_mod(a,b,c,pow(root,j,q),q)
                    assert value == expected % q and pow(value,(q-1)//p,q) == 1
                    high += 1
    return count, singular, high


def check_real_ideals():
    # The quadratic Gauss period in Q(zeta_7) gives explicit coprime Y,bar Y.
    # These controls test the trace-to-ideal step without assuming a Fermat point.
    x = sp.Symbol("x")
    p = 7
    phi = sp.Poly(sp.cyclotomic_poly(p,x),x,domain=sp.ZZ)
    def rem(expression):
        return sp.Poly(expression,x,domain=sp.ZZ).rem(phi).as_expr()
    examples = pairs = 0
    for shift in (0,1,3,4):
        y = shift+1+x+x**2+x**4
        y_bar = rem(shift+1+x**6+x**5+x**3)
        tr = int(rem(y+y_bar))
        norm = int(rem(y*y_bar))
        if gcd(tr,norm) != 1 or tr % p == 0:
            continue
        delta = int(rem(y**p+y_bar**p))
        assert delta % p
        labels = [rem(x**((j*4)%p)*y+x**((-j*4)%p)*y_bar) for j in range(p)]
        assert rem(prod(labels)) == delta
        norms = [abs(int(phi.resultant(sp.Poly(f,x)))) for f in labels]
        assert all(isqrt(n)**2 == n for n in norms)
        assert prod(isqrt(n) for n in norms) == abs(delta)**((p-1)//2)
        for q in sp.factorint(abs(delta)):
            cyclo = phi.set_modulus(q)
            reduced = [sp.Poly(f,x,modulus=q).gcd(cyclo) for f in labels]
            assert sum(r.degree() for r in reduced) == p-1
            for left,right in combinations(reduced,2):
                assert left.gcd(right).degree() == 0
                pairs += 1
        examples += 1
    return examples, pairs


class CyclotomicResidues:
    def __init__(self, p, precision):
        self.p = p
        self.mod = p**precision
        self.precision = precision
        self.zero = (0,)*(p-1)
        self.one = (1,)+(0,)*(p-2)

    def reduce(self, coefficients):
        return tuple((c-coefficients[-1]) % self.mod for c in coefficients[:-1])

    def root(self, exponent):
        data = [0]*self.p
        data[exponent % self.p] = 1
        return self.reduce(data)

    def add(self, a, b):
        return tuple((u+v) % self.mod for u,v in zip(a,b))

    def scale(self, a, factor):
        return tuple(u*factor % self.mod for u in a)

    def mul(self, a, b):
        data = [0]*self.p
        for i,u in enumerate(a):
            for j,v in enumerate(b):
                data[(i+j) % self.p] += u*v
        return self.reduce(data)

    def power(self, a, exponent):
        result = self.one
        while exponent:
            if exponent % 2:
                result = self.mul(result,a)
            a = self.mul(a,a)
            exponent //= 2
        return result

    def conjugate(self, a, j):
        data = [0]*self.p
        for i,u in enumerate(a):
            data[(i*j) % self.p] = u
        return self.reduce(data)

    def inverse_principal(self, a):
        delta = self.add(self.one,self.scale(a,-1))
        assert all(v % self.p == 0 for v in delta)
        result = power = self.one
        for _ in range(1,self.precision):
            power = self.mul(power,delta)
            result = self.add(result,power)
        assert self.mul(result,a) == self.one
        return result

    def real_norm(self, a):
        assert self.conjugate(a,-1) == a
        out = self.one
        for j in range(1,(self.p+1)//2):
            out = self.mul(out,self.conjugate(a,j))
        assert not any(out[1:])
        return out[0]


def check_local_norm_digits():
    count = pairs = 0
    for p in (5,7,11,13):
        g = (p-1)//2
        power_two = 2**(p-1)-1
        depth_two = 0
        while power_two % p == 0:
            power_two //= p
            depth_two += 1
        for h in (3,4):
            precision = 2*h+2
            ring = CyclotomicResidues(p,precision)
            half = pow(2,-1,ring.mod)
            for unit in (1,2):
                x = unit*p**h
                # The exact p-adic Fermat value b=-(1+x^p)^(1/p) has
                # b=-1 mod p^(ph-1). Its central quotient agrees at this precision.
                forward = ring.mul(ring.add(ring.one,ring.scale(ring.root(1),-x)),
                                   ring.add(ring.one,ring.scale(ring.root(-1),x)))
                ratio = ring.mul(forward,ring.inverse_principal(ring.conjugate(forward,-1)))
                z = ring.one
                for k in range(h,precision):
                    residual = ring.add(ratio,ring.scale(ring.power(z,p),-1))
                    assert all(v % p**k == 0 for v in residual)
                    digit = tuple(v//p**k % p for v in residual)
                    z = ring.add(z,ring.scale(digit,p**(k-1)))
                assert ring.power(z,p) == ratio
                # z is determined modulo p^(precision-1). Reduce before taking
                # real norms, so the discarded conjugate correction is immaterial.
                ring = CyclotomicResidues(p,precision-1)
                z = tuple(v % ring.mod for v in z)
                half = pow(2,-1,ring.mod)
                assert ring.mul(z,ring.conjugate(z,-1)) == ring.one
                inv = ring.inverse_principal(ring.scale(ring.add(ring.one,z),half))
                mod = p**(2*h)
                norm_squares = {}
                for j in range(1,p):
                    numerator = ring.mul(ring.root(-j*pow(2,-1,p)),
                                         ring.add(ring.one,ring.mul(ring.root(j),z)))
                    factor = ring.mul(ring.scale(numerator,half),inv)
                    value = ring.real_norm(factor)
                    t = pow(j,-1,p)
                    s = (2*t) % p
                    coefficient = (2*s-p)*(-1)**s+p-1
                    expected = (1-(-1)**t*x-(x*x//p)*coefficient*half) % mod
                    assert (2**g*value)**2 % mod == expected**2 % mod
                    norm_squares[j] = value**2 % mod
                    if depth_two != h:
                        zero_depth = min(depth_two,h)
                        diff = norm_squares[j]-1
                        assert diff % p**zero_depth == 0 and diff % p**(zero_depth+1) != 0
                    count += 1
                for j,k in combinations(range(1,p),2):
                    depth = h if (pow(j,-1,p)-pow(k,-1,p)) % 2 else 2*h-1
                    diff = norm_squares[j]-norm_squares[k]
                    assert diff % p**depth == 0 and diff % p**(depth+1) != 0
                    pairs += 1
                ring = CyclotomicResidues(p,precision)
    return count,pairs


if __name__ == "__main__":
    check_trace()
    rows, singular, high = check_marked_primes()
    examples, pairs = check_real_ideals()
    digits, differences = check_local_norm_digits()
    print(f"Exact cyclic trace; {rows} nonhigh conjugates ({singular} singular), "
          f"{high} high reductions; {examples} integral trace fibres, "
          f"{pairs} pairwise prime-ideal checks; {digits} local norms, "
          f"{differences} exact pairwise norm valuations.")
