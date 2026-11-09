"""Check the zero phase, curved cutoff, and positive averaging obstruction."""

import hashlib
import json
from pathlib import Path

from mpmath import mp


ROOT = Path(__file__).resolve().parent


def single_transform(s, h):
    q = s*h
    return -mp.expm1(-q)/q if q else mp.mpf(1)


def weight(s):
    return 2/((s+1)*(s+2)*(s+3))


def check_kernels():
    modulus_checks = phase_checks = sign_checks = tail_checks = 0
    for eta in (mp.mpf("0.1"), mp.mpf("0.25"), mp.mpf("0.8")):
        for log_p in (mp.mpf("12"), mp.mpf("120"), mp.mpf("1200")):
            x = mp.exp(3*log_p)/120
            r = int(mp.ceil(4*log_p))
            h = 2*eta*log_p/r
            kappa = eta**2*mp.exp(-eta)/270
            for beta in (mp.mpf(0), mp.mpf("0.6"), mp.mpf("0.95"), mp.mpf(1)):
                norm = single_transform(beta, h)
                mean = mp.quad(lambda t: t*mp.exp(-beta*t), [0, h])/(h*norm)
                for q in (mp.mpf("0.01"), mp.mpf("0.4"), mp.mpf("1"),
                          mp.mpf("2"), mp.mpf(8)/3):
                    gamma = q/h
                    s = mp.mpc(beta, gamma)
                    phi = single_transform(s, h)/norm
                    assert abs(phi)**r <= mp.exp(-kappa*gamma**2*log_p)
                    modulus_checks += 1
                    if q <= 1:
                        theta = gamma*(mp.log(x)-r*mean) - sum(
                            mp.atan(gamma/(beta+j)) for j in range(1, 4)
                        )
                        phase = mp.arg(mp.exp(s*mp.log(x))*weight(s)*phi**r)
                        distance = abs(mp.arg(mp.exp(1j*(phase-theta))))
                        assert distance <= r*q**3/3
                        phase_checks += 1
                for q in (mp.mpf(8)/3, mp.mpf(4), mp.mpf(12)):
                    s = mp.mpc(beta, q/h)
                    assert abs(single_transform(s, h)/norm) <= 3*mp.sqrt(17)/16
                    tail_checks += 1
                if log_p >= 120:
                    for offset in (mp.mpf("-0.01"), 0, mp.mpf("0.01")):
                        gamma = (2*mp.pi/5 + offset)/log_p
                        for scale in (2, mp.mpf("2.2"), mp.mpf("2.5"), mp.mpf("2.8"), 3):
                            phase = mp.exp(1j*gamma*scale*log_p)*weight(mp.mpc(beta, gamma))
                            assert phase.real <= -mp.mpf("0.75")*abs(phase)
                            sign_checks += 1
    assert (3*mp.sqrt(17)/16)**4 < 1/mp.e
    return {"modulus_checks": modulus_checks, "phase_checks": phase_checks,
            "tail_checks": tail_checks, "unavoidable_sign_checks": sign_checks}


def check_curve():
    count = 0
    log_p = mp.mpf(500)
    for eta in (mp.mpf("0.1"), mp.mpf("0.25"), mp.mpf("0.8")):
        kappa = eta**2*mp.exp(-eta)/270
        scale = 3-eta
        c = 2/scale
        for gamma in (0, 1, 5, 10):
            beta = 1 - 1/scale - c*mp.log(log_p)/log_p + kappa*gamma**2/scale
            actual = (scale*(beta-1) - kappa*gamma**2)*log_p
            expected = -log_p - scale*c*mp.log(log_p)
            assert abs(actual-expected) < mp.mpf("1e-45")
            count += 1
    return count


def main():
    mp.dps = 60
    sources = (Path(__file__).name, "SECOND_CASE_ZERO_PHASE_WINDOW.md",
               "SECOND_CASE_TWIST_ZERO_DENSITY.md", "SECOND_CASE_BOUNDED_ZERO_WINDOW.md")
    result = {"kernel_checks": check_kernels(), "curved_cutoff_checks": check_curve(),
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_zero_phase_window_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(result["kernel_checks"], result["curved_cutoff_checks"])


if __name__ == "__main__":
    main()
