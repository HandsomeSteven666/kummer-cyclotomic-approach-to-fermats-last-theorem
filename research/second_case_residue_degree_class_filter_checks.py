"""Check exact-degree projection and the Vandiver-free 1327 inputs."""

import hashlib
import json
from math import gcd
from pathlib import Path

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from sympy import divisors, mobius, primitive_root, totient

from second_case_cusp_two_ratio_checks import nonsplit_ratios
from second_case_spectral_auxiliary_checks import irregular_indices


ROOT = Path(__file__).resolve().parent


def check_exact_degrees():
    count = 0
    for order in (6, 12, 30, 66, 1326):
        for f in divisors(order):
            if f % 2 == 0:
                continue
            terms = [(int(d), int(mobius(f//d))) for d in divisors(f)]
            assert sum(d*sign for d, sign in terms) == totient(f)
            for exponent in range(order):
                element_order = order//gcd(exponent, order)
                value = sum(sign for d, sign in terms if d % element_order == 0)
                assert value == int(element_order == f)
                count += 1
    return count


def relative_class_number(p):
    modulus = p**3
    g = int(primitive_root(p))
    lift = pow(g, p*p, modulus)
    residues = [pow(g, j, p) for j in range(p-1)]
    sums = {}
    for m in range(1, p-1, 2):
        step = pow(lift, -m, modulus)
        power = 1
        total = 0
        for a in residues:
            total = (total+a*power) % modulus
            power = power*step % modulus
        sums[m] = total
    assert sums[1] % p != 0
    assert all(value % p == 0 for m, value in sums.items() if m != 1)
    assert [m for m, value in sums.items() if value % (p*p) == 0] == [861]
    assert sums[861] == 1241454945 != 0
    independent = sum(a*pow(pow(a, p*p, modulus), -861, modulus)
                      for a in range(1, p)) % modulus
    assert independent == sums[861]
    return {"primitive_root": g, "power_sums_mod_p_cubed": sums,
            "relative_class_number_p_valuation": 1}


def check_seed():
    p, ell, k = 1327, 347, 466
    modulus = [345, 9, 0, 1]
    row = nonsplit_ratios(p, ell, modulus)
    assert row["residue_degree"] == 3 and row["ratios"] == []
    assert irregular_indices(p) == [k] and k % 3 == 1
    e = (ell**3-1)//p
    d = e//(ell-1)
    assert e % p and d == 91 and p > 1+12*(d-1)
    field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)(modulus), var="w")
    xi = field(row["root"])
    logs = {xi**j: j for j in range(p)}
    symbol = 0
    for j in range(1, (p+1)//2):
        eta = xi**((1-j)*pow(2, -1, p) % p)*(1-xi**j)/(1-xi)
        symbol += pow(j, -k, p)*logs[eta**e]
    assert symbol % p == 1132
    return row | {"index": k, "symbol": symbol % p, "d": d}


def main():
    sources = (Path(__file__).name, "SECOND_CASE_RESIDUE_DEGREE_CLASS_FILTER.md",
               "SECOND_CASE_EVEN_RADICAL_DESCENT.md", "second_case_cusp_two_ratio_checks.py",
               "second_case_spectral_auxiliary_checks.py")
    result = {"exact_degree_checks": check_exact_degrees(), "relative_class_number": relative_class_number(1327),
              "seed": check_seed(), "sha256": {
                  name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in sources
              }}
    (ROOT/"second_case_residue_degree_class_filter_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["exact_degree_checks"], result["seed"])


if __name__ == "__main__":
    main()
