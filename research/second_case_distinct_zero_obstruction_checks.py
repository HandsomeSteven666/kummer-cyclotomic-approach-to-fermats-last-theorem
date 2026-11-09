"""Verify the scale exponents and the finite annihilation certificate."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from mpmath import mp


ROOT = Path(__file__).resolve().parent


def check_exponents():
    lower_scale = Fraction(17, 8)
    # Exponents of the four terms of the character average, divided by y.
    relative = (-1, 1-lower_scale/2, Fraction(1, 2)-lower_scale/3, -lower_scale/6)
    assert max(relative) == -Fraction(1, 16)
    threshold_saving = Fraction(1, 64)
    exceptional_exponent = 1 + threshold_saving + max(relative)
    assert exceptional_exponent == 1-Fraction(3, 64)
    effective_scale = 3-Fraction(1, 2)-Fraction(1, 8)
    low_zero_exponent = 1-effective_scale*(1-Fraction(4, 7))
    assert low_zero_exponent == -Fraction(1, 56)
    return {"relative_mean_exponents": [str(t) for t in relative],
            "exceptional_set_exponent": str(exceptional_exponent),
            "low_zero_exponent": str(low_zero_exponent)}


def multiply_linear(coefficients, root):
    output = [0]*(len(coefficients)+1)
    for index, value in enumerate(coefficients):
        output[index] -= value*root
        output[index+1] += value
    return [value/(1-root) for value in output]


def check_annihilator(nodes, coefficients):
    unique = list(dict.fromkeys(nodes))
    polynomial = [mp.mpf(1)]
    for node in unique:
        polynomial = multiply_linear(polynomial, node)
    tolerance = mp.mpf("1e-55")
    assert abs(sum(polynomial)-1) < tolerance
    for node in unique:
        assert abs(mp.polyval(polynomial[::-1], node)) < tolerance
    samples = [1+sum(coefficient*node**j for coefficient, node in zip(coefficients, nodes))
               for j in range(len(unique)+1)]
    annihilated = sum(weight*sample for weight, sample in zip(polynomial, samples))
    assert abs(annihilated-1) < tolerance
    radius = max(abs(node) for node in unique)
    norm_bound = ((1+radius)/(1-radius))**len(unique)
    assert sum(abs(value) for value in polynomial) <= norm_bound + tolerance
    assert max(abs(sample) for sample in samples)*norm_bound >= 1-tolerance
    return {"input_terms": len(nodes), "different_nodes": len(unique),
            "sampling_points": len(samples)}


def check_models():
    real = mp.mpf("0.4")
    complex_node = mp.mpc("0.3", "0.4")
    repeated = check_annihilator([real]*16, [-mp.mpf(1)/16]*16)
    conjugate_pair = check_annihilator([complex_node, complex_node.conjugate(), real],
                                      [mp.mpc(3, 4), mp.mpc(3, -4), -7])
    # Two distinct imaginary parts can alias on the sampling grid.
    step = mp.mpf("0.3")
    rho = mp.mpc("0.8", "2.1")
    aliased = rho + 2j*mp.pi/step
    first = mp.exp((rho-1)*step)
    second = mp.exp((aliased-1)*step)
    assert abs(first-second) < mp.mpf("1e-55")
    alias_model = check_annihilator([first, first], [-4, 5])
    left = mp.mpc("-0.3", "0.4")
    pair = multiply_linear(multiply_linear([mp.mpf(1)], left), left.conjugate())
    assert abs(sum(abs(coefficient) for coefficient in pair)-1) < mp.mpf("1e-55")
    return {"repeated": repeated, "conjugates": conjugate_pair,
            "alias": alias_model, "alias_distinct_zero_positions": 2,
            "left_half_plane_pair_norm": 1}


def main():
    mp.dps = 75
    sources = (Path(__file__).name, "SECOND_CASE_DISTINCT_ZERO_OBSTRUCTION.md",
               "SECOND_CASE_TWO_SCALE_ZERO_BALANCE.md", "SECOND_CASE_ZERO_PHASE_WINDOW.md")
    result = {"exponents": check_exponents(), "interpolation_models": check_models(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_distinct_zero_obstruction_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["exponents"], result["interpolation_models"])


if __name__ == "__main__":
    main()
