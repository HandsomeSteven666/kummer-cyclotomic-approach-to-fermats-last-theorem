"""Verify the two-scale identity and the low-height cancellation."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from mpmath import mp

from second_case_zero_phase_window_checks import single_transform, weight


ROOT = Path(__file__).resolve().parent


def check_transfers():
    identities = band_checks = 0
    for log_p in (mp.mpf(120), mp.mpf(480), mp.mpf(1920)):
        for shift, eta in ((mp.mpf("0.2"), mp.mpf("0.25")),
                           (mp.mpf("0.6"), mp.mpf("0.1"))):
            r = int(mp.ceil(4*log_p))
            h = 2*eta*log_p/r
            log_x_plus = 3*log_p - mp.log(120)
            log_x_minus = log_x_plus - shift*log_p
            assert log_x_minus - r*h >= 2*log_p
            delta = mp.mpf("0.06")
            q = mp.mpf("0.75")*mp.exp(shift*delta*log_p)
            main = weight(mp.mpf(1))*single_transform(mp.mpf(1), h)**r
            for beta in (mp.mpf("0.61"), mp.mpf("0.83"), 1-delta):
                for offset in (mp.mpf("-0.01"), mp.mpf(0), mp.mpf("0.01")):
                    gamma = (2*mp.pi/5 + offset)/log_p
                    rho = mp.mpc(beta, gamma)
                    factor = weight(rho)*single_transform(rho, h)**r/main
                    top = mp.exp((rho-1)*log_x_plus)*factor
                    bottom = mp.exp((rho-1)*log_x_minus)*factor
                    ratio = mp.exp(shift*(1-rho)*log_p)
                    assert abs(bottom/(ratio*top)-1) < mp.mpf("1e-48")
                    identities += 1
                    assert -top.real >= mp.mpf("0.75")*abs(top)
                    assert -bottom.real >= q*(-top.real)
                    assert (top-bottom/q).real >= 0
                    band_checks += 1
    return {"scale_identities": identities, "band_cancellations": band_checks}


def check_balance_models():
    q = Fraction(4)
    # This example passes both necessary one-scale negative-mass tests,
    # but cannot match the two equalities without outside positive mass.
    band_only = {"top_negative": Fraction(1), "bottom_negative": q,
                 "outside_top_negative": Fraction(0), "outside_bottom_positive": Fraction(0)}
    assert min(band_only["top_negative"], band_only["bottom_negative"]) >= 1
    assert band_only["outside_top_negative"] + band_only["outside_bottom_positive"]/q < 1-1/q

    exact_models = 0
    for top_band in (Fraction(0), Fraction(1, 2), Fraction(1), Fraction(2)):
        for bottom_band in (q*top_band, q*top_band + 1):
            top_outside = top_band - 1
            bottom_outside = bottom_band - 1
            assert top_outside-top_band == bottom_outside-bottom_band == -1
            n_plus = max(0, -top_outside)
            p_minus = max(0, bottom_outside)
            assert n_plus+p_minus/q >= 1-1/q
            exact_models += 1
    return {"band_only_obstruction": {key: str(value) for key, value in band_only.items()},
            "exact_balance_models": exact_models}


def main():
    mp.dps = 65
    sources = (Path(__file__).name, "SECOND_CASE_TWO_SCALE_ZERO_BALANCE.md",
               "SECOND_CASE_ZERO_PHASE_WINDOW.md", "SECOND_CASE_TWIST_ZERO_DENSITY.md",
               "second_case_zero_phase_window_checks.py")
    result = {"kernel_checks": check_transfers(), "balance_models": check_balance_models(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_two_scale_zero_balance_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["kernel_checks"], result["balance_models"]["exact_balance_models"])


if __name__ == "__main__":
    main()
