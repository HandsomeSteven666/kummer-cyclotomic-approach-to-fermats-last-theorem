"""Check the signed polynomial and its explicit low-height region."""

import hashlib
import json
from fractions import Fraction
from math import comb
from pathlib import Path

from mpmath import mp


ROOT = Path(__file__).resolve().parent


def check_constants():
    eta = Fraction(1, 1024)
    theta = Fraction(1, 512)
    sigma = Fraction(1, 128)
    scale = 3-eta
    beta = 1-1/scale
    ceiling = beta+theta
    assert beta == Fraction(2047, 3071)
    assert ceiling-Fraction(2, 3) == theta-Fraction(1, 9213) > 0
    assert 2*theta == sigma/2
    assert Fraction(20, 3)/eta < 7000
    assert Fraction(23409, 65536)*Fraction(11, 4)*Fraction(64, 63) < 1
    assert theta**2+Fraction(1, 200)**2 < Fraction(3, 500)**2
    assert (Fraction(12, 497)**2 * Fraction(11, 4)**7) < 1
    assert (beta-Fraction(4, 7))**2 + Fraction(1, 200)**2 < Fraction(1, 10)**2
    assert Fraction(7, 2)-scale == Fraction(1, 2)+eta
    return {"beta_center": str(beta), "beta_ceiling": str(ceiling),
            "beta_ceiling_decimal": float(ceiling),
            "margin_above_two_thirds": str(ceiling-Fraction(2, 3)),
            "low_rectangle_saving": str((Fraction(7, 2)-scale)*theta)}


def check_filter():
    theta = mp.mpf(1)/512
    center = mp.mpf(2047)/3071
    c = mp.exp(center-1)
    assert mp.log((1+c)/(1-c)) < 2
    identities = 0
    for n in (1, 3, 9, 21):
        weights = [comb(n, j)*(-c)**j/(1-c)**n for j in range(n+1)]
        assert abs(sum(weights)-1) < mp.mpf("1e-55")
        assert abs(sum(abs(w) for w in weights)/((1+c)/(1-c))**n-1) < mp.mpf("1e-55")
        for rho in (center, mp.mpc("0.6", "0.005"), mp.mpc("0.8", "1.3")):
            from_samples = sum(w*mp.exp(j*(1-rho)) for j, w in enumerate(weights))
            expected = ((1-mp.exp(center-rho))/(1-c))**n
            assert abs(from_samples-expected) < mp.mpf("1e-50")*max(1, abs(expected))
            identities += 1
    regions = 0
    for beta in (mp.mpf(4)/7, center-theta, center, center+theta):
        for gamma in (mp.mpf(0), mp.mpf("0.001"), mp.mpf("0.005")):
            modulus = abs((1-mp.exp(center-mp.mpc(beta, gamma)))/(1-c))
            assert modulus < (1 if beta < center-theta else mp.exp(-mp.mpf("3.5")))
            regions += 1
    return {"weight_identities": identities, "region_samples": regions}


def main():
    mp.dps = 75
    sources = (Path(__file__).name, "SECOND_CASE_SIGNED_ZERO_FILTER.md",
               "SECOND_CASE_DISTINCT_ZERO_OBSTRUCTION.md", "SECOND_CASE_ZERO_PHASE_WINDOW.md")
    result = {"constants": check_constants(), "filter_checks": check_filter(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_signed_zero_filter_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["constants"], result["filter_checks"])


if __name__ == "__main__":
    main()
