"""Verify norm-one fibres and actual circular-unit symbols."""

import hashlib
import json
from collections import Counter
from math import comb
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import factorint, isprime, primitive_root


ROOT = Path(__file__).resolve().parent


def fibre_bound(f):
    degree = f*comb(f-1, (f-1)//2)
    assert degree == sum((2*j-f)*comb(f, j) for j in range((f+1)//2, f+1))
    return degree-2**(f-1)


def norm_model(ell, modulus):
    f = len(modulus)-1
    field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)(modulus), var="w")
    n = (ell**f-1)//(ell-1)
    generator = field.gen()**(ell-1)
    assert generator**n == 1
    assert all(generator**(n//q) != 1 for q in factorint(n))
    counts = Counter()
    for i in range(1, n):
        x = generator**i
        w = (1-x)**2/x
        counts[w**(ell-1)] += 1
    # The c=1 fibre can contain norm-one base-field points if ell-1
    # and f are not coprime. The proof excludes these on mu_p only.
    maximum = max((size for c, size in counts.items() if c != 1), default=0)
    assert maximum <= fibre_bound(f)
    return {"ell": ell, "f": f, "checked_points": n-1, "maximum_nonunit_fibre": maximum,
            "bound": fibre_bound(f)}


def check_symbols(p, ell, modulus=None):
    assert isprime(p) and isprime(ell)
    if modulus is None:
        f = 1
        field = fq_default_ctx(ell, 1)
        xi = field(pow(int(primitive_root(ell)), (ell-1)//p, ell))
    else:
        f = len(modulus)-1
        field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)(modulus), var="w")
        xi = field.gen()**((ell**f-1)//p)
    e = (ell**f-1)//p
    assert xi != 1 and xi**p == 1
    assert pow(ell, f, p) == 1 and all(pow(ell, i, p) != 1 for i in range(1, f))
    inverse_two = pow(2, -1, p)
    product_w = field(1)
    values = set()
    first_w = (1-xi)**2/xi
    for j in range(1, p):
        x = xi**j
        w = (1-x)**2/x
        product_w *= w
        eta = xi**((1-j)*inverse_two % p)*(1-x)/(1-xi)
        assert eta**2 == w/first_w
        values.add(eta**e)
        if f > 1:
            assert w**(ell-1) != 1
    assert product_w == field(p*p)
    assert len(values) > 1
    if f > 1:
        d = (ell**f-1)//(p*(ell-1))
        assert p > 1 + f*2**(f-1)*(d-1)
        assert p-1 > fibre_bound(f)*(d-1)
    return {"p": p, "ell": ell, "f": f, "distinct_symbols": len(values)}


def main():
    modulus_five = [9, 0, 10, 0, 0, 1]
    binary_modulus = [1, 1, 0, 1]
    sources = (Path(__file__).name, "SECOND_CASE_AUTOMATIC_CIRCULAR_SYMBOL.md",
               "SECOND_CASE_NORM_FIBRE_NO_EXCEPTIONS.md", "SECOND_CASE_EVEN_RADICAL_DESCENT.md")
    result = {
        "norm_models": [norm_model(2, binary_modulus), norm_model(7, [4, 0, 6, 1]),
                        norm_model(11, modulus_five)],
        "actual_symbols": [check_symbols(7, 2, binary_modulus),
                           check_symbols(79, 23, [18, 2, 0, 1]),
                           check_symbols(3221, 11, modulus_five),
                           check_symbols(2003, 73261729), check_symbols(4001, 256128017)],
        "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                   for name in sources},
    }
    (ROOT/"second_case_automatic_circular_symbol_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["norm_models"], result["actual_symbols"])


if __name__ == "__main__":
    main()
