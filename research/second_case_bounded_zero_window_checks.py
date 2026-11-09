"""Cross-check the convolution and the scales in the bounded zero window."""

import hashlib
import json
from math import comb, factorial
from pathlib import Path

from mpmath import mp


ROOT = Path(__file__).resolve().parent


def transform(s, b, r):
    if s == 0:
        return mp.mpf(1)
    q = s*b/r
    return (-mp.expm1(-q)/q)**r


def density_integral(s, b, r):
    integral = mp.mpc(0)
    for interval in range(r):
        def integrand(t):
            density = sum((-1)**j * comb(r, j) * (t-j)**(r-1)
                          for j in range(interval + 1))/factorial(r-1)
            return density*mp.exp(-s*b*t/r)

        integral += mp.quad(integrand, [interval, interval + 1])
    return integral


def check_transforms():
    mellin = 0
    for s in (mp.mpf(0), mp.mpf(1), mp.mpc("0.2", "0.1"), mp.mpc("0.7", "6")):
        integral = mp.quad(lambda u: u**s*(1-u)**2, [0, 1])
        assert abs(integral - 2/((s+1)*(s+2)*(s+3))) < mp.mpf("1e-48")
        mellin += 1
    convolutions = 0
    moments = 0
    tails = 0
    for r in (1, 2, 3, 5, 8):
        for b in (mp.mpf("0.6"), mp.mpf("2.3"), mp.mpf(7)):
            for s in (0, 1, mp.mpc("0.2", "0.1"), mp.mpc("0.7", "6")):
                assert abs(density_integral(s, b, r) - transform(s, b, r)) < mp.mpf("1e-48")
                convolutions += 1
            main = transform(1, b, r)
            assert main >= mp.exp(-b/2)
            for beta in (0, mp.mpf("0.5"), mp.mpf("0.65"), 1):
                assert transform(beta, b, r)/main <= mp.exp((1-beta)*b/2)
                moments += 1
                for multiple in (4, 5, 16):
                    height = multiple*r/b
                    assert abs(transform(mp.mpc(beta, height), b, r)) <= mp.mpf(2)**(-r)
                    tails += 1
    return {"mellin_integrals": mellin, "convolution_integrals": convolutions,
            "tilted_moment_bounds": moments, "tail_bounds": tails}


def check_scales():
    rows = []
    for beta in (mp.mpf("0.55"), mp.mpf("0.60"), mp.mpf("0.66")):
        eta = (3-1/(1-beta))/2
        assert 0 < eta < 1
        main_exponent = 1-(3-eta)*(1-beta)
        tail_exponent = 1 + eta - 4*mp.log(2)
        prime_power_exponent = 1-(3-eta)/2
        assert max(main_exponent, tail_exponent, prime_power_exponent) < 0
        rows.append({"beta": str(beta), "height_cap": float(10/eta),
                     "low_zero_error_exponent": float(main_exponent),
                     "high_zero_error_exponent": float(tail_exponent),
                     "prime_power_error_exponent": float(prime_power_exponent)})
    varying_boundary = []
    for c in (mp.mpf("0.34"), mp.mpf("0.5"), mp.mpf("1")):
        kappa = 3*c-1
        exponent = 1-3*c+kappa/6
        assert kappa > 0 and exponent < 0
        varying_boundary.append({"c": str(c), "kappa": float(kappa),
                                 "low_zero_log_error_exponent": float(exponent)})
    return {"fixed_boundary": rows, "varying_boundary": varying_boundary}


def main():
    mp.dps = 60
    sources = (Path(__file__).name, "SECOND_CASE_BOUNDED_ZERO_WINDOW.md",
               "SECOND_CASE_FINITE_ZERO_WINDOW.md")
    result = {"kernel_checks": check_transforms(), "parameter_checks": check_scales(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_bounded_zero_window_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["kernel_checks"])


if __name__ == "__main__":
    main()
