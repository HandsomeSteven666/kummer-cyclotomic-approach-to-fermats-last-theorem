"""Verify a second-case descent with an action-order-eight character."""

import json
from math import gcd
from pathlib import Path

from sympy import Symbol, isprime, primitive_root, resultant

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols, relative_sum


P = 3664249
ELL = 102598973
INDICES = (39940, 1374094, 3441970)


def octic_class_number():
    generator = int(primitive_root(P))
    kernel_order = (P - 1) // 8
    coset_sums = [0] * 8
    residue = 1
    for exponent in range(P - 1):
        coset_sums[exponent % 8] += residue
        residue = residue * generator % P
    assert residue == 1 and all(total % P == 0 for total in coset_sums)
    assert all(coset_sums[j] + coset_sums[j + 4] == P * kernel_order for j in range(4))
    coefficients = [2 * (total // P) - kernel_order for total in coset_sums[:4]]
    x = Symbol("x")
    norm = int(resultant(x**4 + 1, sum(c * x**j for j, c in enumerate(coefficients)), x))
    class_number, remainder = divmod(norm, 8)
    assert remainder == 0 and class_number == 59417 * P
    return {"generator": generator, "kernel_order": kernel_order, "coset_sums": coset_sums,
            "bernoulli_coefficients": coefficients, "relative_class_number": class_number}


def main():
    assert isprime(P) and isprime(ELL)
    e, remainder = divmod(ELL - 1, P)
    assert remainder == 0 and 0 < e < P
    orders = [(P - 1) // gcd(k - 1, P - 1) for k in INDICES]
    assert 8 in orders

    # A collision of two subset sums provides the signed relation.
    n = (P ** len(INDICES)).bit_length()
    weight = n * (n + 1) // 2
    assert 2**n > P ** len(INDICES)
    assert 216 * P * e * weight**2 < (P - 2 * n)**3
    assert 24 * weight < P - 2 * n
    assert tuple(bernoulli_indices(P)) == INDICES
    print("All irregular indices and both descent inequalities checked.", flush=True)

    xi = pow(int(primitive_root(ELL)), e, ELL)
    assert xi != 1 and pow(xi, P, ELL) == 1
    symbols = circular_symbols(P, ELL, xi, tuple(-k for k in INDICES))
    assert all(digit != 0 for _, digit in symbols)
    print(f"Independent circular-unit products agree: {symbols}.", flush=True)

    rows = []
    for k, order, (symbol, digit) in zip(INDICES, orders, symbols, strict=True):
        relative = relative_sum(P, k)
        rows.append({
            "index": k, "action_order": order, "symbol": symbol,
            "symbol_digit": digit, "relative_sum_mod_p_cubed": relative,
        })
        print(f"k={k}: relative class number input checked.", flush=True)

    result = {"p": P, "ell": ELL, "e": e, "xi": xi, "relation_size_bound": n,
              "relation_weight_bound": weight, "indices": rows, "octic_subfield": octic_class_number()}
    path = Path(__file__).with_name("second_case_exact_order_checks.json")
    path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
