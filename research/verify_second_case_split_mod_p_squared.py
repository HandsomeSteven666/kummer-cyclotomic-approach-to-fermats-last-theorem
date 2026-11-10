"""Check a split auxiliary prime whose group cofactor is divisible by p."""

import json
from collections import defaultdict
from pathlib import Path

from sympy import divisors, isprime, primitive_root, totient

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum


ROOT = Path(__file__).resolve().parent
P, K, ELL = 1951237, 254574, 15229303320677
ODD = [(1, -1), (3, 1), (5, 1), (6, 1), (7, -1), (8, -1), (9, 1), (11, 1)]
EVEN = [(1, 1), (2, -1), (4, 1), (5, -1), (7, 1), (12, 1), (13, -1),
        (14, -1), (15, -1), (16, 1)]


def even_divisor(terms, plus):
    exponents = defaultdict(int)
    for b, coefficient in terms:
        for order in divisors(2*b if plus else b):
            if not plus or b % order:
                exponents[int(order)] += coefficient
    weights = {order: int(totient(order)) for order, exponent in exponents.items() if exponent}
    zeros = sum(size*exponents[order] for order, size in weights.items() if exponents[order] > 0)
    poles = -sum(size*exponents[order] for order, size in weights.items() if exponents[order] < 0)
    return {"finite_support_size": sum(weights.values()), "degree": max(zeros, poles)}


def main():
    assert isprime(P) and isprime(ELL) and ELL == 4*P*P+1
    e = (ELL-1)//P
    assert bernoulli_indices(P) == [K]
    for terms, power in ((ODD, P-K), (EVEN, K)):
        assert len({b for b, _ in terms}) == len(terms)
        assert all(1 <= b < P and c in (-1, 1) for b, c in terms)
        assert sum(c*pow(b, power, P) for b, c in terms) % P == 0
    assert sum(c for _, c in EVEN) == 0
    odd_weight, even_weight = (sum(b for b, _ in terms) for terms in (ODD, EVEN))
    odd_points, even_points = P-2*len(ODD), P-1
    odd_cubed, odd_linear = 108*P*e*odd_weight**2, 12*P*e*odd_weight
    even_cubed, even_linear = 54*P*e*even_weight**2, 12*P*e*even_weight
    assert odd_cubed < odd_points**3 and odd_linear < ELL*odd_points
    assert even_cubed < even_points**3 and even_linear < ELL*even_points
    divisors_by_sign = {name: even_divisor(EVEN, sign) for name, sign in (("minus", False), ("plus", True))}
    assert all(0 < v["degree"] <= even_weight and 0 < v["finite_support_size"] <= even_weight
               for v in divisors_by_sign.values())
    xi = pow(int(primitive_root(ELL)), e, ELL)
    assert xi != 1 and pow(xi, P, ELL) == 1
    (symbol, digit), = circular_symbols(P, ELL, xi, (-K,))
    assert digit != 0
    relative = relative_sum(P, K)
    result = {"p": P, "ell": ELL, "e": e, "xi": xi, "irregular_indices": [K],
              "odd_relation": ODD, "even_relation": EVEN, "odd_weight": odd_weight,
              "even_weight": even_weight, "odd_common_points": odd_points,
              "even_common_points": even_points, "odd_first_bound_cubed": odd_cubed,
              "odd_second_bound_numerator": odd_linear, "even_first_bound_cubed": even_cubed,
              "even_second_bound_numerator": even_linear, "even_rational_functions": divisors_by_sign,
              "symbol": symbol, "symbol_digit": digit, "relative_sum_mod_p_cubed": relative}
    (ROOT/"second_case_split_mod_p_squared_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(f"p={P}, ell={ELL}: seed and retention passed, detection digit {digit}, relative sum {relative}.")


if __name__ == "__main__":
    main()
