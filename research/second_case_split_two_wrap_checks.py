"""Integer elimination for the first eleven two-folding layers and a prime-pair filter."""

import argparse
import hashlib
import json
from itertools import combinations, permutations
from math import gcd, lcm
from pathlib import Path

import sympy as s
from flint import fmpq_poly, fmpz_mod_poly_ctx, fmpz_mpoly_ctx, fmpz_poly

from second_case_split_auxiliary_bound_checks import finite_check, irregular_indices, prime


ROOT = Path(__file__).resolve().parent
h = s.Symbol("h")
p = 2*h+1
CTX = fmpz_mpoly_ctx.get(("h", "t"))
H, T = CTX.gens()


def ratio(e, base, index):
    d = int(s.expand(index-base))
    if d < 0:
        return s.together(s.cancel(s.prod((base+1-i)/(e-base+i) for i in range(1,1-d))))
    return s.together(s.cancel(s.prod((e-base-i)/(base+i+1) for i in range(d))))


def integer_h_poly(x):
    poly = s.Poly(s.cancel(x), h, domain=s.ZZ)
    return CTX.from_dict({(i,0):int(c) for (i,),c in poly.terms()})


def row(e, i, boundary=None):
    ratios = []
    for q in range(3):
        base = h+q*p
        if q == 2 and boundary is not None and boundary < 2:
            base = e
        left = (ratio(e,base,h-i+q*p)
                if q < 2 or boundary is None or 2-i <= boundary else s.Integer(0))
        right = (ratio(e,base,h+1+i+q*p)
                 if q < 2 or boundary is None or 3+i <= boundary else s.Integer(0))
        ratios.append((left,right))
    denominator = s.Poly(1,h,domain=s.ZZ)
    factors = [s.Poly(s.fraction(x)[1],h,domain=s.ZZ) for pair in ratios for x in pair]
    for factor in factors:
        denominator = denominator.lcm(factor)
    assert all(denominator.div(factor)[1].is_zero for factor in factors)
    denominator = denominator.as_expr()
    return [integer_h_poly(denominator*a) - T**(2*i+1)*integer_h_poly(denominator*b)
            for a,b in ratios]


def determinant(rows, indices):
    matrix = [rows[i] for i in indices]
    return sum((-1)**sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
               * matrix[0][perm[0]]*matrix[1][perm[1]]*matrix[2][perm[2]]
               for perm in permutations(range(3)))


def univariate(poly):
    values = poly.to_dict()
    assert all(j == 0 for i,j in values)
    return fmpz_poly([int(values.get((i,0),0))
                      for i in range(max((i for i,j in values),default=-1)+1)])


def reduce_boundary(poly, ell_poly):
    by_t = {}
    for (i,j),value in poly.to_dict().items():
        by_t.setdefault(j,{})[i] = int(value)
    entries = {}
    denominator = 1
    for j,terms in by_t.items():
        remainder = fmpq_poly([terms.get(i,0) for i in range(max(terms)+1)]) % ell_poly
        for i,c in enumerate(remainder):
            if c:
                entries[i,j] = c
                denominator = lcm(denominator,int(c.denominator))
    if not entries:
        return CTX.constant(0)
    # Only powers of the leading coefficient 10 were inverted.
    d = denominator
    for q in (2,5):
        while d % q == 0:
            d //= q
    assert d == 1
    lowest_t = min(j for i,j in entries)
    return CTX.from_dict({(i,j-lowest_t):int(c*denominator)
                          for (i,j),c in entries.items()})


def small_factors(n, bound):
    assert n > 0
    result = {}
    for q in range(2,bound+1):
        if not prime(q):
            continue
        while n % q == 0:
            result[q] = result.get(q,0)+1
            n //= q
    assert n == 1
    return result


def boundary_checks():
    output = {}
    for b in range(-2,9):
        e = 5*h+b
        ell = s.Poly(p*e+1,h)
        if b in (-1,6,8):
            factors = {-1:h*(10*h+3),6:(h+1)*(10*h+7),8:(2*h+3)*(5*h+3)}
            assert s.expand(ell.as_expr()-factors[b]) == 0
            output[b] = {"composite":str(factors[b])}
            continue
        ell_int = fmpz_poly([int(c) for c in reversed(ell.all_coeffs())])
        rows = [row(e,i,b) for i in range(7)]
        polys = []
        for indices in combinations(range(7),3):
            reduced = reduce_boundary(determinant(rows,indices),fmpq_poly(ell_int))
            if reduced and reduced not in polys:
                polys.append(reduced)
        integers = [abs(int(univariate(polys[0].resultant(v,1)).resultant(ell_int)))
                    for v in polys[1:]]
        certificate = gcd(*integers)
        output[b] = {"number_of_minors":len(polys),
                     "factors":small_factors(certificate,163)}
    return output


def small_checks():
    cases = []
    for p0 in (7,11,13):
        h0 = (p0-1)//2
        for e in range(2,5*h0+9,2):
            ell = e*p0+1
            if not prime(ell):
                continue
            xi = next(z for a in range(2,ell) if (z := pow(a,e,ell)) != 1)
            finite_check(p0,ell,e,xi)
            assert surviving_polynomial(p0,ell).degree() == 0
            cases.append([p0,ell,e])
    return cases


def surviving_polynomial(p0, ell):
    e = (ell-1)//p0
    ctx = fmpz_mod_poly_ctx(ell)
    inverse = [0,1]+[0]*(e-1)
    coefficients = [1]
    for k in range(1,e+1):
        if k > 1:
            inverse[k] = -(ell//k)*inverse[ell%k] % ell
        coefficients.append(coefficients[-1]*(e+1-k)*inverse[k] % ell)
    common = ctx(0)
    for j in range((p0-1)//2,0,-1):
        values = [0]*(e-j+1)
        for k in range(j,e+1,p0):
            values[k-j] = coefficients[k]
        for k in range(p0-j,e+1,p0):
            values[k-j] = -coefficients[k]
        common = common.gcd(ctx(values))
        if common.degree() == 0:
            return common
    if not common:
        raise AssertionError("The first residue coefficient is nonzero")
    variable = ctx([0,1])
    return common.gcd(pow(variable,ell-1,common)-1)


def larger_examples():
    examples = []
    for p0,ell,xi,k,expected,overlap in (
            (37,4219,2565,32,18,2),(103,35227,33422,24,45,2)):
        assert prime(p0) and prime(ell) and (ell-1)%p0 == 0
        e = (ell-1)//p0
        assert 3*p0 < e <= (7*p0-15)//2
        assert surviving_polynomial(p0,ell).degree() == 0
        finite_check(p0,ell,e,xi)
        assert sum(pow(a,e,ell)==pow((1-a)%ell,e,ell)==1 for a in range(2,ell)) == overlap
        assert irregular_indices(p0) == [k]
        logs = {pow(xi,j,ell):j for j in range(p0)}
        assert len(logs)==p0 and pow(xi,p0,ell)==1
        total = 0
        for j in range(1,(p0+1)//2):
            unit = pow(xi,((1-j)*pow(2,-1,p0))%p0,ell)
            unit = unit*(1-pow(xi,j,ell))*pow(1-xi,-1,ell)%ell
            total += pow(j,-k,p0)*logs[pow(unit,e,ell)]
        assert total%p0 == expected
        examples.append({"p":p0,"ell":ell,"e":e,"root":xi,"irregular_index":k,
                         "character_value":expected,"nonconsecutive_intersection":overlap})
    return examples


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--p",type=int)
    parser.add_argument("--ell",type=int)
    args = parser.parse_args()
    if args.p is not None or args.ell is not None:
        if (args.p is None or args.ell is None or args.p < 7 or not prime(args.p)
                or not prime(args.ell) or args.ell % args.p != 1):
            parser.error("Supply primes p >= 7 and ell = 1 mod p")
        print(surviving_polynomial(args.p,args.ell))
        return
    sources = ("SECOND_CASE_SPLIT_TWO_WRAP.md",Path(__file__).name,
               "second_case_split_auxiliary_bound_checks.py")
    positive_control = surviving_polynomial(7,197)
    assert list(positive_control.coeffs()) == [196,0,1]
    record = {"boundary":boundary_checks(), "small_prime_pairs":small_checks(),
              "larger_detection_examples":larger_examples(),
              "positive_control":{"p":7,"ell":197,"surviving_polynomial":str(positive_control)},
              "input_sha256":{name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in sources}}
    (ROOT/"second_case_split_two_wrap_checks.json").write_text(
        json.dumps(record,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(f"Checked {len(record['boundary'])} boundary layers and "
          f"{len(record['small_prime_pairs'])} small prime pairs")


if __name__ == "__main__":
    main()
