"""Verify the character projections and the density estimate parameters."""

import hashlib
import json
from math import log
from pathlib import Path

from sympy import Poly, cyclotomic_poly, divisors, primitive_root, symbols


ROOT = Path(__file__).resolve().parent
X = symbols("X")


def check_group(p, a):
    d = (p - 1) // a
    generator = int(primitive_root(p))
    action = [pow(generator, d*j, p) for j in range(a)]
    remaining = set(range(1, p))
    orbits = []
    while remaining:
        representative = min(remaining)
        orbit = [representative*c % p for c in action]
        assert len(set(orbit)) == a
        remaining.difference_update(orbit)
        orbits.append(orbit)
    assert len(orbits) == d

    for translation in range(p):
        coefficients = [0]*p
        for orbit in orbits:
            for exponent in orbit:
                coefficients[exponent*translation % p] += 1
        # Reduce the sum in Z[zeta_p] using 1+zeta_p+...+zeta_p^(p-1)=0.
        reduced = [coefficient - coefficients[-1] for coefficient in coefficients[:-1]]
        assert reduced == [p*int(translation == 0)-1] + [0]*(p-2)

    modulus = Poly(cyclotomic_poly(d, X), X)
    for coordinate in range(d):
        projector = Poly(sum(X**(j*coordinate % d) for j in range(d)), X)
        assert projector.rem(modulus) == Poly(d*int(coordinate == 0), X)
    for twist in range(d):
        # The trace vanishes outside U. On U, restriction to inertia
        # is a times the twist, so the average reduces to this sum / d.
        invariant = Poly(sum(X**(twist*j % d) for j in range(d)), X).rem(modulus)
        assert invariant == Poly(d*int(twist == 0), X)
    assert (p - 1)//2 % a != 0
    assert d*(a-1) == p-1-d
    return {"p": p, "a": a, "d": d, "translation_traces": p,
            "kernel_projection_checks": d, "inertia_checks": d,
            "trivial_twist_conductor_exponent": d*(a-1),
            "other_twist_conductor_exponent": d*a}


def check_budget(p, a):
    d = (p-1)//a
    height = log(p)
    log_q = a*log(a) + log(p*d) + (a+1)*log(p)
    log_family_size_bound = log_q + a*log(height)
    assert log_family_size_bound <= 6*a*log(p)
    # A sample constant in the algebraic substitution. The proof takes
    # C_0 from the zero density theorem, not from this finite check.
    sample_constant = 12
    delta = log(d)/(2*sample_constant*a*log(p))
    assert abs(sample_constant*a*delta*log(p) - log(d)/2) < 1e-12
    assert d*a < p and a*d == p-1
    return {"p": p, "a": a, "d": d, "log_family_bound": log_family_size_bound,
            "log_coarse_bound": 6*a*log(p), "sample_delta": delta}


def main():
    models = [check_group(p, int(a)) for p in (7, 13, 19, 31, 37, 61, 67, 109)
              for a in divisors(p-1) if ((p-1)//a) % 2]
    assert any(row["a"] % row["d"] == 0 and row["d"] > 1 for row in models)
    budgets = [check_budget(p, a) for p, a in ((101, 4), (109, 4), (1327, 442),
                                                (1000000009, 8))]
    sources = (Path(__file__).name, "SECOND_CASE_TWIST_ZERO_DENSITY.md",
               "SECOND_CASE_BOUNDED_ZERO_WINDOW.md",
               "SECOND_CASE_ACTION_KERNEL_DETECTION.md")
    result = {"group_models": models, "density_parameter_models": budgets,
              "sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                         for name in sources}}
    (ROOT/"second_case_twist_zero_density_checks.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n"
    )
    print(len(models), "group models;", sum(row["translation_traces"] for row in models),
          "translation traces;", sum(row["kernel_projection_checks"] for row in models),
          "kernel projectors")


if __name__ == "__main__":
    main()
