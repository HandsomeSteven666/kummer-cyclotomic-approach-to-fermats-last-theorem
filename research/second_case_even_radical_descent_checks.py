"""Check the even radical class map and splitting inclusion-exclusion."""

import hashlib
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

from second_case_cusp_two_ratio_checks import split_ratios
from second_case_spectral_auxiliary_checks import irregular_indices, prime


ROOT = Path(__file__).resolve().parent
SUBSETS = [tuple(j for j in range(3) if mask & (1 << j)) for mask in range(8)]


def check_splitting(p, rank):
    n = p**rank
    target_count = 0
    powers_checked = 0
    for coordinates in product(range(p), repeat=rank+3):
        base, lines = coordinates[:rank], coordinates[rank:]
        expected = not any(base) and all(lines)
        target_count += expected
        for exponent in (1, 2, p):
            weight = Fraction(0)
            for subset in SUBSETS:
                degree = n*p**len(subset)
                restricted = base + tuple(lines[j] for j in subset)
                residue_degree = p if any(restricted) else 1
                if exponent % residue_degree == 0:
                    primes_above = degree//residue_degree
                    weight += (-1)**len(subset)*Fraction(primes_above*residue_degree, degree)
            assert weight == int(expected and exponent % p != 0)
            powers_checked += 1
    assert Fraction(target_count, n*p**3) == Fraction(p-1, p)**3/n
    return {"p": p, "plus_rank": rank, "powers_checked": powers_checked,
            "target_density": str(Fraction(target_count, n*p**3))}


def check_class_differences():
    count = 0
    for p in (5, 7, 11):
        h = (p-1)//2
        for values in product(range(p), repeat=h-1):
            defects = values + (-sum(values) % p,)
            for defect in defects:
                norm_product = sum(defect-other for other in defects) % p
                assert norm_product == h*defect % p
                count += 1
    return count


def check_actual_seed():
    p, ell, xi = 37, 149, 16
    e = (ell-1)//p
    assert prime(p) and prime(ell) and e % p and pow(xi, p, ell) == 1 and xi != 1
    assert irregular_indices(p) == [32]
    logs = {pow(xi, j, ell): j for j in range(p)}
    half_inverse = pow(2, -1, p)
    v = pow(xi, -half_inverse, ell)*(1+xi) % ell
    v_symbol = logs[pow(v, e, ell)]
    fourier = 0
    for j in range(1, (p+1)//2):
        eta = pow(xi, (1-j)*half_inverse, ell)*(1-pow(xi, j, ell))*pow(1-xi, -1, ell) % ell
        fourier += pow(j, -32, p)*logs[pow(eta, e, ell)]
    ratios = split_ratios(p, ell, xi)
    direct = [t for t in range(1, ell) if all(
        pow(1+t*pow(xi, j, ell), e, ell) == pow(1+t*pow(xi, -j, ell), e, ell)
        for j in range(1, p)
    )]
    assert ratios == direct == []
    assert v_symbol == 11 and fourier % p == 13
    return {"p": p, "ell": ell, "xi": xi, "v_symbol": v_symbol,
            "fourier_32": fourier % p, "ratios": ratios}


def main():
    sources = (Path(__file__).name, "SECOND_CASE_EVEN_RADICAL_DESCENT.md",
               "SECOND_CASE_NORM_IDEAL_DESCENT.md", "SECOND_CASE_SMALL_PRIME_DETECTION.md",
               "second_case_cusp_two_ratio_checks.py", "second_case_spectral_auxiliary_checks.py")
    result = {"finite_group_models": [check_splitting(p, rank) for p, rank in
                                     ((5, 0), (5, 1), (5, 2), (7, 1))],
              "class_difference_checks": check_class_differences(),
              "actual_seed": check_actual_seed(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_even_radical_descent_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(sum(row["powers_checked"] for row in result["finite_group_models"]),
          result["class_difference_checks"], result["actual_seed"])


if __name__ == "__main__":
    main()
