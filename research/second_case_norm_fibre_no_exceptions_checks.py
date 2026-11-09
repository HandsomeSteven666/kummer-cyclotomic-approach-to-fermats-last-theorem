"""Verify exceptional norm fibres and the improved odd-degree seed bound."""

import hashlib
import json
from collections import Counter
from math import comb
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx, nmod_poly
from sympy import factorint

from second_case_cusp_two_ratio_checks import nonsplit_ratios


ROOT = Path(__file__).resolve().parent


def eliminant_at_c_one(ell, f, t):
    v = nmod_poly([0, 1], ell)
    one = nmod_poly([1], ell)
    root_sum = (v - one) * pow(t, -1, ell)
    power_sums = [2 * one, root_sum]
    for i in range(2, f + 1):
        power_sums.append(root_sum * power_sums[i - 1] + v * power_sums[i - 2])
    eliminant = one
    for j in range((f + 1) // 2):
        pair = (-v)**f - (-v)**j * power_sums[f - 2*j] + one
        eliminant *= pair**comb(f, j)
    return eliminant


def check_exceptional_fibres(ell, modulus):
    f = len(modulus) - 1
    n = (ell**f - 1) // (ell - 1)
    bound = f * 2**(f - 1)
    field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)(modulus), var="w")
    generator = field.gen()**(ell - 1)
    assert generator**n == 1
    assert all(generator**(n // q) != 1 for q in factorint(n))
    points = [generator**j for j in range(n)]
    rows = []
    for t in range(1, ell):
        if t*t % ell == 1 or pow(t, f, ell) != ell - 1:
            continue
        sizes = Counter()
        for x in points:
            numerator = 1 + t*x
            denominator = x + t
            if numerator != 0 and denominator != 0:
                value = x*numerator/denominator
                sizes[value**(ell - 1)] += 1
        maximum = max(sizes.values())
        assert maximum <= bound - 2
        eliminant = eliminant_at_c_one(ell, f, t)
        assert eliminant and eliminant[0] == 0 and eliminant.degree() <= bound - 1
        order = next(i for i, coefficient in enumerate(eliminant.coeffs()) if coefficient)
        rows.append({"t": t, "maximum_fibre": maximum,
                     "eliminant_degree_at_c_one": eliminant.degree(),
                     "eliminant_order_at_zero": order})
    assert rows
    return {"ell": ell, "f": f, "points_checked": n * len(rows), "exceptional_ratios": rows}


def check_seed(p, ell, modulus, old_resultant):
    row = nonsplit_ratios(p, ell, modulus)
    f = row["residue_degree"]
    d = (ell**f - 1) // (p * (ell - 1))
    bound = f * 2**(f - 1)
    assert not row["ratios"] and p > 1 + bound*(d - 1)
    assert p <= bound*d or old_resultant % ell == 0
    field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)(modulus), var="w")
    xi = field(row["root"])
    points = [xi**j for j in range(p)]
    for t in range(1, ell):
        if t*t % ell == 1:
            continue
        fibre = [x for x in points if (x*(1+t*x)/(x+t))**(ell - 1) == 1]
        assert fibre == [field(1)]
    row.update(d=d, new_threshold=1 + bound*(d - 1), old_threshold=bound*d,
               old_resultant_mod_ell=old_resultant % ell)
    return row


def main():
    modulus_five = [9, 0, 10, 0, 0, 1]
    seeds = [check_seed(79, 23, [18, 2, 0, 1], -28),
             check_seed(3221, 11, modulus_five, -3751)]
    models = [check_exceptional_fibres(7, [4, 0, 6, 1]),
              check_exceptional_fibres(11, modulus_five)]
    sources = (Path(__file__).name, "SECOND_CASE_NORM_FIBRE_NO_EXCEPTIONS.md",
               "SECOND_CASE_NONSPLIT_NORM_FIBRES.md", "second_case_cusp_two_ratio_checks.py")
    result = {"seed_examples": seeds, "fibre_models": models,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_norm_fibre_no_exceptions_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(len(seeds), "seeds checked by two algorithms;",
          sum(row["points_checked"] for row in models), "exceptional norm-fibre points checked")


if __name__ == "__main__":
    main()
