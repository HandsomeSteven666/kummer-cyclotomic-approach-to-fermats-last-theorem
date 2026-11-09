"""Verify finite examples of the nonsplit norm-fibre seed bound."""

import hashlib
import json
from collections import Counter
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import factorint, resultant, symbols

from second_case_cusp_two_ratio_checks import nonsplit_ratios
from second_case_spectral_auxiliary_checks import irregular_indices


ROOT = Path(__file__).resolve().parent


def check_fibres(ell, modulus):
    f = len(modulus)-1
    n = (ell**f-1)//(ell-1)
    field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)(modulus), var="w")
    generator = field.gen()**(ell-1)
    assert generator**n == 1
    assert all(generator**(n//q) != 1 for q in factorint(n))
    points = [generator**j for j in range(n)]
    largest = 0
    tested = 0
    for t in range(1, ell):
        if t*t % ell == 1 or pow(t, f, ell) == (-1)**f % ell:
            continue
        sizes = Counter()
        for x in points:
            if x+t and 1+t*x:
                value = x*(1+t*x)/(x+t)
                sizes[value**(ell-1)] += 1
        maximum = max(sizes.values(), default=0)
        assert maximum <= f*2**(f-1)
        largest = max(largest, maximum)
        tested += len(points)
    return {"ell": ell, "f": f, "points_checked": tested, "maximum_fibre": largest}


def check_seed(p, ell, modulus, obstruction):
    row = nonsplit_ratios(p, ell, modulus)
    f = row["residue_degree"]
    n = (ell**f-1)//(ell-1)
    assert p*p > f*2**(f-1)*n and obstruction % ell
    assert all(pow(t, f, ell) == ell-1 for t in row["ratios"])
    inverse_powers = {pow(t, -p, ell) for t in row["ratios"]}
    assert inverse_powers.isdisjoint({(-1-t) % ell for t in inverse_powers})
    return row


def actual_character(row):
    p, ell, f = row["p"], row["ell"], row["residue_degree"]
    field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)(row["modulus"]), var="w")
    e = (ell**f-1)//p
    xi = field(row["root"])
    powers = [xi**j for j in range(p)]
    logs = {value: j for j, value in enumerate(powers)}
    half = range(1, (p+1)//2)
    symbols = [logs[(powers[(1-j)*pow(2, -1, p) % p]*(1-powers[j])/(1-xi))**e]
               for j in half]
    return {k: sum(pow(j, -k, p)*digit for j, digit in zip(half, symbols)) % p
            for k in irregular_indices(p)}


def main():
    x = symbols("x")
    obstructions = {f: int(resultant(x**f-1, (1-x)**f-1, x)) for f in (3, 5, 7)}
    assert obstructions == {3: -28, 5: -3751, 7: -6835648}
    examples = [
        (13, 3, [1, 2, 0, 1]),
        (61, 13, [11, 2, 0, 1]),
        (631, 43, [40, 1, 0, 1]),
        (1327, 347, [345, 9, 0, 1]),
        (2801, 7, [4, 1, 0, 0, 0, 1]),
        (1093, 3, [1, 0, 2, 0, 0, 0, 0, 1]),
    ]
    rows = [check_seed(p, ell, modulus, obstructions[len(modulus)-1])
            for p, ell, modulus in examples]
    target = next(row for row in rows if row["p"] == 1327)
    target["irregular_character_symbols"] = actual_character(target)
    assert target["irregular_character_symbols"] == {466: 1132}
    assert 120*347**3 > 1327**3 and target["ratios"] == []
    fibres = [check_fibres(ell, modulus) for ell, modulus in (
        (3, [1, 2, 0, 1]), (13, [11, 2, 0, 1]), (7, [4, 1, 0, 0, 0, 1])
    )]
    sources = (Path(__file__).name, "SECOND_CASE_NONSPLIT_NORM_FIBRES.md",
               "second_case_cusp_two_ratio_checks.py", "second_case_spectral_auxiliary_checks.py")
    result = {"resultants": obstructions, "seed_examples": rows, "fibre_models": fibres,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_nonsplit_norm_fibre_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(len(rows), "nonsplit seeds;", sum(row["points_checked"] for row in fibres),
          "norm-one fibre points checked")


if __name__ == "__main__":
    main()
