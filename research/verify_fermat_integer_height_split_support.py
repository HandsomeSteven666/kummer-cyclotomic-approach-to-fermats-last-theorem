"""Checks for the height estimates and the single visible character classification."""

from fractions import Fraction
from itertools import product

from flint import arb, ctx
from sympy import cosh, expand, log, primerange, series, sinh, symbols


def real_intervals():
    count = 0
    for p in (7, 11, 37, 131, 691):
        for denominator in (2, 3, 4, 8, 32, 256):
            ctx.prec = p*denominator.bit_length()+128
            for sign in (-1, 1):
                t = arb(sign) / denominator
                s = (1 + t**p).root(p)
                # Geometric sum avoids division by a tiny s-1.
                total = arb(1)
                for _ in range(p-1):
                    total = 1 + total*s
                ratio = (total/p).root(p)
                value = -p*ratio*((1+t).root(p)-(s-t).root(p))/t
                assert abs(value+2) < 20*t*t
                assert abs(ratio-1) < 2*abs(t)**p/p
                count += 1
    return count


def phase_models():
    p = 7
    units = range(1,p)
    half_group = range(1,(p+1)//2)
    coherent = varying = 0
    for u,v in product(range(p), repeat=2):
        if not (u or v):
            continue
        circle = [(u*i*i+v*i**4) % p for i in range(p)]
        for k,first_center,singular in product((2,4),units,range(p)):
            # Restore the unobserved value at the first center in every way.
            row = [None]+[(circle[(i-first_center) % p]-circle[i]) % p for i in units]
            row[first_center] = singular
            if len(set(row[1:])) == 1:
                continue
            options = [[first_center]]
            for t in list(half_group)[1:]:
                possible = []
                for b in units:
                    offsets = {(circle[t*(i-b) % p]-circle[t*i % p]
                                - pow(t,k,p)*row[i]) % p for i in units if i != b}
                    if len(offsets) == 1:
                        possible.append(b)
                options.append(possible)
            for labels in product(*options):
                if len(set(labels)) == 1:
                    assert (k == 2 and v == 0) or (k == 4 and u == 0)
                    coherent += 1
                else:
                    assert v == 0 and labels == tuple(first_center*pow(t,k-2,p) % p
                                                      for t in half_group)
                    varying += 1
    assert coherent and varying
    return coherent, varying


def finite_bounds():
    for p in primerange(7,400):
        e_num, e_den = 2*p-1, p*(p-1)
        # Small and large t contradictions at the minimum admissible h=3.
        assert 3*e_num < e_den and p**6 > 320 and p**2 > 16
        assert 5*p*(p-3) > 6*(2*p+5)
        assert 3*p*(p-1)-2*p > (p-1)*(3+(p+1)//2)
        for r in range(6):
            s = r*(r+1)//2
            if p-1 > 4*s:
                assert (3*(p-1)+3)//4 - s > (p-1)//2


def trace_digits():
    # In Q[C_p], represent p(1+T^b)/(1-T^b) by integer coefficients.
    def multiply(f,g):
        p = len(f)
        out = [0]*p
        for i,a in enumerate(f):
            for j,c in enumerate(g):
                out[(i+j) % p] += a*c
        return out

    def trace(f, power):
        p = len(f)
        return Fraction(p*f[0]-sum(f), p**power)

    def reduce(value,p):
        return value.numerator*pow(value.denominator,-1,p) % p

    X,U = symbols("X U")
    polynomial = series(log(cosh(X)+U*sinh(X)),X,0,4).removeO()
    assert expand(polynomial-(U*X+(1-U**2)*X**2/2+(U**3-U)*X**3/3)) == 0
    count = 0
    for p in primerange(7,60):
        vectors = {}
        for b in range(1,p):
            base = [0]*p
            base[0] = -p
            for a in range(1,p):
                base[a*b % p] = -2*a
            vectors[b] = base
        traces = {}
        for b,v in vectors.items():
            cubed = multiply(multiply(v,v),v)
            prod_uv = multiply(vectors[1],v)
            mixed = trace(multiply(multiply(vectors[1],vectors[1]),prod_uv),4)
            reverse = trace(multiply(vectors[1],cubed),4)
            first = trace(prod_uv,2)
            second = (trace(multiply(vectors[1],vectors[1]),2)
                      -trace(multiply(prod_uv,prod_uv),4))/2
            third = ((p*p-1)*mixed+trace(multiply(multiply(prod_uv,prod_uv),prod_uv),6))/3
            traces[b] = (first, second, third)
            inverse = pow(b,-1,p)
            assert (3*reduce(first,p)+b+inverse) % p == 0
            assert (45*reduce(mixed-reverse,p)-(b-inverse)**3) % p == 0
        for b,(first,second,third) in traces.items():
            inverse = pow(b,-1,p)
            assert (first,second) == traces[inverse][:2]
            if b != inverse:
                assert reduce(third-traces[inverse][2],p)
            assert {c for c,t in traces.items() if reduce(t[0]-first,p) == 0} == {b,inverse}
        count += p-1
    return count


if __name__ == "__main__":
    finite_bounds()
    print("Real interval evaluations:", real_intervals())
    print("Formal p=7 phase models (constant and varying labels):", phase_models())
    print("Exact cyclotomic trace triples:", trace_digits())
