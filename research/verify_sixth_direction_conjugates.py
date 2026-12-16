"""Exact checks for the six conjugate-character rows and the special directions."""

from sympy import Matrix, Symbol, cancel, eye, factor


def coefficient(n, a):
    kappa = 1 - 3 * (n % 3 == 0)
    sign = (-1)**n
    last = -2 * (-1)**(n//2) * a if n % 2 == 0 else 0
    return Matrix([0, -sign*kappa, kappa, sign, 1, last])


def check_special_columns():
    a, b = Symbol("a"), Symbol("b")
    m = Matrix([[0,1,1,1,1,a], [1,0,-1,-a,1,-1], [-1,-1,0,1,-a,-1],
                [1,a,1,0,b,b], [1,-1,-a,-b,0,-b], [-a,-1,1,b,-b,0]])
    d = (a+1)**2 - 3*b
    assert factor(m.det() + (a-2)**2*d**2) == 0
    integral = (d*m.inv()).applyfunc(cancel)
    assert all(cancel((a-2)*entry).is_polynomial(a,b) for entry in integral)
    assert (integral*m-d*eye(6)).applyfunc(cancel) == Matrix.zeros(6,6)
    first = (integral*coefficient(1,a)).applyfunc(cancel)
    assert list(first.subs({a:8,b:27})) == [0,18,18,-2,-2,-4]
    second = cancel((integral*coefficient(2,a))[0]/a)
    assert cancel(second+2*(a**3-2*a*b+b+1)/(a*(a-2))) == 0
    assert 2*second.subs({a:8,b:27}) == -9
    block = Matrix.hstack(*(coefficient(n,a) for n in (1,3,2,4,6)))
    assert factor(block[1:,:].det()/a) in (-144,144)


def log1p(x, modulus):
    """Terms through degree six, at the precision used for the local logs."""
    result = x*0
    power = x
    for n in range(1, 7):
        result += (-1)**(n-1)*power*pow(n,-1,modulus)
        power *= x
    return result


def check_cyclotomic_log(p, h, k):
    from flint import fmpz_mod_poly_ctx, fmpz_poly
    from math import gcd

    modulus = p**(7*h)
    ring = fmpz_mod_poly_ctx(modulus)
    cyclo = ring(list(fmpz_poly.cyclotomic(p)))
    z = ring.gen()
    iz = pow(z, p-1, cyclo)
    r = 2*p**h
    weights = [0]+[pow(j,k*p**(7*h),modulus) for j in range(1,p)]

    def quadratic(t):
        def q(v):
            return log1p((v+v*v) % cyclo,modulus)
        return (q(iz*t)-q(z*t)) % cyclo

    def linear(t):
        return (log1p(-iz*t,modulus)-log1p(-z*t,modulus)) % cyclo

    # z^(p-1) is replaced by -1-z-...-z^(p-2) by polynomial reduction.
    # Sum of nontrivial character values is zero, including for k=1.
    logs = [ring(0), quadratic(-r), -quadratic(r), linear(-r),
            linear(r), -linear(-r*r)]
    observed = [sum(int(x)*weights[j] for j,x in enumerate(v)) % modulus for v in logs]
    a = pow(weights[2],-1,modulus)
    predicted = Matrix.zeros(6,1)
    for n in range(1,7):
        assert gcd(n,modulus)==1
        predicted += (2*weights[n]*pow(n,-1,modulus)*r**n)*coefficient(n,a)
    assert observed == [int(x)%modulus for x in predicted]


def check_integer_pairs():
    a, b, c = Symbol("a"), Symbol("b"), Symbol("c")
    def quadratic(x, y):
        return x*x+x*y+y*y
    pairs = [(b*b-c*a, quadratic(b,c)), (quadratic(a,b), c*c-a*b),
             (a*a-b*c, quadratic(c,a))]
    for slope, (left,right) in zip((-1,0,1),pairs):
        expected = a*a+slope*a*c
        assert (left.subs(b,-a)-expected).expand()==0
        assert (right.subs(b,-a)-expected-c*c).expand()==0
    for p in (37,59,67,101):
        for h in (3,4):
            av,cv = 7, 3*p**h
            bv = -av+2*p**(p*h-1)
            values = [[int(v.subs({a:av,b:bv,c:cv})) for v in pair] for pair in pairs]
            for i, pair in enumerate(values):
                for j, other in enumerate(values):
                    for left in pair:
                        for right in other:
                            if left!=right:
                                order = 2*h if i==j else h
                                assert (left-right)%p**order==0 and (left-right)%p**(order+1)!=0


if __name__ == "__main__":
    from math import gcd

    check_special_columns()
    check_integer_pairs()
    print("Symbolic minors, inverse rows, coefficient span, and six integer differences verified.")
    count = 0
    for p in (37,59,67):
        m = (p-1)//gcd(3,p-1)
        for t in range(1,m):
            if gcd(t,m)==1:
                check_cyclotomic_log(p,3,(-3*t)%(p-1))
                count += 1
    print(f"Six full local entries checked at each of {count} conjugate characters.")
