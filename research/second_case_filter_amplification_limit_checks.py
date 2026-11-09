"""Verify the exponents, harmonic measure, and single-root Jensen cost."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from mpmath import mp


ROOT = Path(__file__).resolve().parent


def check_rational_bounds():
    eta = Fraction(1, 1024)
    budget = Fraction(1, 128)
    global_exponent = budget + (Fraction(1, 2)+eta)*Fraction(3, 7)
    assert global_exponent < Fraction(1, 4)
    assert global_exponent-1 < -Fraction(3, 4)
    assert Fraction(20, 3)/eta < 7000
    tail_measure = Fraction(1, 66000)
    amplified_measure = 3*tail_measure-4*Fraction(1, 200000)
    assert amplified_measure > Fraction(1, 50000)
    delta = Fraction(3, 7)
    x_min = Fraction(2, 21)
    denominator = delta**2+1
    ratio = 1+4*delta*x_min/denominator
    assert ratio == Fraction(33, 29)
    return {"global_exponent": str(global_exponent), "tail_exponent": str(global_exponent-1),
            "amplified_measure_before_error": str(amplified_measure),
            "minimum_squared_root_ratio": str(ratio)}


def check_harmonic_measure():
    beta = mp.mpf(2)/3
    delta = 1-beta
    height = mp.mpf(7000)
    # With gamma = 1/v, the two unbounded tails become a bounded integral.
    integral = 2*mp.quad(lambda v: delta/(mp.pi*(1+delta**2*v**2)), [0, 1/height])
    closed = 2*mp.atan(delta/height)/mp.pi
    assert abs(integral-closed) < mp.mpf("1e-55")
    assert closed > mp.mpf(1)/66000
    return str(closed)


def check_blaschke_model():
    beta = mp.mpf(4)/7
    delta = 1-beta
    checks = 0
    for root in (mp.mpc(mp.mpf(2)/3, 1), mp.mpc("0.8", "0.17"), mp.mpc("0.93", "0.0")):
        node = (root-1)/(root+1-2*beta)
        expected = mp.log(1/abs(node))
        assert expected >= mp.log(mp.mpf(33)/29)/2
        for gamma in (0, mp.mpf("0.3"), 1, 100):
            s = mp.mpc(beta, gamma)
            factor = ((s-root)/(s+root.conjugate()-2*beta) *
                      (1+root.conjugate()-2*beta)/(1-root))
            assert abs(mp.log(abs(factor))-expected) < mp.mpf("1e-55")
            checks += 1
        assert abs(beta+delta*(1+node)/(1-node)-root) < mp.mpf("1e-55")
    return checks


def main():
    mp.dps = 65
    sources = (Path(__file__).name, "SECOND_CASE_FILTER_AMPLIFICATION_LIMIT.md",
               "SECOND_CASE_SIGNED_ZERO_FILTER.md", "SECOND_CASE_ZERO_PHASE_WINDOW.md")
    result = {"exact_bounds": check_rational_bounds(),
              "harmonic_tail_measure": check_harmonic_measure(),
              "blaschke_boundary_checks": check_blaschke_model(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_filter_amplification_limit_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["exact_bounds"], result["blaschke_boundary_checks"])


if __name__ == "__main__":
    main()
