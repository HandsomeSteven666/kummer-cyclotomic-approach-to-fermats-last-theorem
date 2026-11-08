"""Exact elimination certificates for the split auxiliary-prime bound."""

import hashlib
import json
from math import gcd, prod
from pathlib import Path

import sympy as s
from flint import fmpz_poly

from second_case_spectral_auxiliary_checks import irregular_indices, prime


ROOT = Path(__file__).resolve().parent
h, t = s.symbols("h t")
p = 2*h + 1


def binomial_ratio(e, displacement, shift=0):
    j = h + shift
    if displacement < 0:
        return s.prod((j+1-x)/(e-j+x) for x in range(1, 1-displacement))
    return s.prod((e-j-x)/(j+x+1) for x in range(displacement))


def elimination(e, boundary=None):
    def pair(i):
        a = binomial_ratio(e,-i) - t**(2*i+1)*binomial_ratio(e,i+1)
        d = binomial_ratio(e,-i,p)
        if boundary is None or i <= boundary-2:
            d -= t**(2*i+1)*binomial_ratio(e,i+1,p)
        return a, d

    a, d = pair(0)
    polynomials = []
    for i in range(1, 5):
        a_i, d_i = pair(i)
        numerator = s.fraction(s.factor(a_i*d-d_i*a))[0]
        polynomials.append(numerator)
    return [s.Poly(s.resultant(polynomials[0], value, t), h)
            for value in polynomials[1:]]


def factored_integer(value, factors):
    assert value > 0 and all(prime(q) for q in factors)
    assert prod(q**power for q,power in factors.items()) == value
    return {"gcd": str(value), "factorization": factors}


def exact_resultant(a, b):
    result = int(a.resultant(b))
    first, second = (fmpz_poly([int(c) for c in reversed(poly.all_coeffs())])
                     for poly in (a, b))
    assert int(first.resultant(second)) == result
    return result


def symbolic_checks():
    e = 3*h
    center = (h+1)/(2*h)
    r1 = center**3 * binomial_ratio(e,2)/binomial_ratio(e,-1)-1
    r2 = center**5 * binomial_ratio(e,3)/binomial_ratio(e,-2)-1
    expected = -(h-1)*p*(3*h+1)*(3*h**4+8*h**3+1)/(8*h**5*(h+1)*(h+2)*(h+3))
    assert s.cancel((h-1)/(2*h+2)*r2-e*r1-expected) == 0
    l0 = p*e+1
    assert s.rem(3*h**4+8*h**3+1,l0,h) == (19*h+39)/24
    assert s.resultant(l0,19*h+39,h) == 2**5*227
    assert s.expand(p*(3*h+4)+1-(h+1)*(6*h+5)) == 0
    assert s.expand(p*(3*h+5)+1-(2*h+3)*(3*h+2)) == 0

    boundary_factors = ({2:57,3:7}, {2:64,3:30,13:1}, {2:81,3:15,5:2,19:2})
    middle = {}
    for boundary, factors in enumerate(boundary_factors, 1):
        e = 3*h + boundary
        values = [abs(exact_resultant(r, s.Poly(p*e+1,h)))
                  for r in elimination(e, boundary)]
        assert all(values)
        middle[boundary] = factored_integer(gcd(*values), factors)

    simple = [
        h,h+1,h+2,2*h-1,2*h+1,3*h+1,3*h+2,4*h+1,
        2*h*h+h+1,2*h*h+2*h+1,3*h*h+3*h+1,
        6*h*h+3*h+1,6*h*h+5*h+2,8*h*h+8*h+3,
    ]
    first, second, third = elimination(-1/p)
    content, factors = first.factor_list()
    simple = {s.Poly(v,h) for v in simple}
    remaining = [(q,n) for q,n in factors if q not in simple]
    assert {q for q,n in factors if q in simple} == simple
    assert len(remaining) == 1 and remaining[0][0].degree() == 18 and remaining[0][1] == 1
    large = remaining[0][0]
    assert abs(content) == 2**23*3**4
    residual_resultants = []
    residual_degrees = []
    for poly in (second,third):
        for factor in simple:
            while poly.rem(factor).is_zero:
                poly = poly.exquo(factor)
        residual_degrees.append(poly.degree())
        residual_resultants.append(abs(exact_resultant(large, poly)))
    assert residual_degrees == [48,81] and all(residual_resultants)
    factors = {2:979,3:240,5:17,7:24,11:2,13:10,17:4,23:1,59:4,1553:2}
    return {"endpoint_resultant": 2**5*227, "middle": middle,
            "double_wrap": factored_integer(gcd(*residual_resultants), factors),
            "double_wrap_first_content": int(content), "residual_degrees": residual_degrees}


def finite_check(p, ell, e, xi):
    assert pow(xi,p,ell) == 1 and xi != 1
    roots = [pow(xi,j,ell) for j in range(1,(p+1)//2)]
    for t in range(1,ell):
        assert any(pow((1+t*z)%ell,e,ell) != pow((1+t*pow(z,-1,ell))%ell,e,ell)
                   for z in roots), (p,ell,t)


def finite_examples():
    cases = []
    for p in range(7,32):
        if not prime(p):
            continue
        for e in range(2,(5*p-11)//2+1,2):
            ell = e*p+1
            if not prime(ell):
                continue
            xi = next(z for a in range(2,ell) if (z := pow(a,e,ell)) != 1)
            finite_check(p,ell,e,xi)
            cases.append((p,ell))
    p, ell, e, xi = 37, 2887, 78, 1136
    assert prime(ell) and ell == e*p+1 and 2*p < e <= (5*p-11)//2
    finite_check(p,ell,e,xi)
    overlap = sum(pow(a,e,ell) == pow((1-a)%ell,e,ell) == 1 for a in range(2,ell))
    assert overlap == 8 and irregular_indices(p) == [32]
    logs = {pow(xi,j,ell):j for j in range(p)}
    d = 0
    for j in range(1,(p+1)//2):
        unit = pow(xi,((1-j)*pow(2,-1,p))%p,ell)*(1-pow(xi,j,ell))*pow(1-xi,-1,ell)%ell
        d += pow(j,-32,p)*logs[pow(unit,e,ell)]
    assert d % p == 36
    return {"small_exception_cases":cases, "example":{"p":p,"ell":ell,"e":e,"root":xi,
                 "nonconsecutive_intersection":overlap,"D_32":d%p}}


def main():
    sources = ("SECOND_CASE_SPLIT_AUXILIARY_BOUND.md", Path(__file__).name,
               "second_case_spectral_auxiliary_checks.py")
    result = {"symbolic":symbolic_checks(), "finite":finite_examples(),
              "input_sha256":{name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in sources}}
    (ROOT/"second_case_split_auxiliary_bound_checks.json").write_text(
        json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(f"{len(result['finite']['small_exception_cases'])} small prime pairs, "
          "all resultant certificates and the p=37 detection example verified")


if __name__ == "__main__":
    main()
