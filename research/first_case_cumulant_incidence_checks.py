"""Recompute finite algebra checks for the two cumulant incidence bounds."""

import hashlib
import json
from collections import Counter
from math import comb, factorial
from pathlib import Path

from sympy import Poly, cyclotomic_poly, primerange, symbols


ROOT = Path(__file__).resolve().parent


def orbit(t, p):
    inverse_t = pow(t, -1, p)
    inverse_complement = pow(1 - t, -1, p)
    return frozenset(x % p for x in (
        t, 1 - t, inverse_t, 1 - inverse_t,
        inverse_complement, 1 - inverse_complement,
    ))


def order_at_most(v, p, limit):
    power = 1
    for d in range(1, limit + 1):
        power = power * v % p
        if power == 1:
            return d
    return None


def main():
    t, v = symbols("t v")
    factor = Poly(t * (1 - t), t)
    kappa = Poly(t, t)
    weight_limit, order_limit, prime_limit = 36, 12, 211
    certificates = {}
    cyclotomics = {d: Poly(cyclotomic_poly(d, v), v)
                   for d in range(3, order_limit + 1)}
    for m in range(2, weight_limit + 1):
        kappa = factor * kappa.diff()
        a = kappa.exquo(factor)
        assert a.nth(0) == 1 and abs(a.LC()) == factorial(m - 1)
        reciprocal = Poly.from_list(list(reversed(a.all_coeffs())), t)
        r = abs(int(a.resultant(reciprocal)))
        assert 1 <= r <= factorial(m - 1) ** (2 * (m - 2))

        # Alternating binomial coefficients come from the formal series,
        # independently of the Eulerian coefficient recurrence in the proof.
        e = Poly(sum(
            sum((-1) ** k * comb(m, k) * (j + 1 - k) ** (m - 1)
                for k in range(j + 1)) * v ** j
            for j in range(m - 1)
        ), v)
        assert e.degree() == m - 2
        assert min(e.all_coeffs()) > 0 and e.eval(1) == factorial(m - 1)
        cleared = Poly(sum(c * (-t) ** j * (1 - t) ** (m - 2 - j)
                           for (j,), c in e.terms()), t)
        assert cleared == a
        components = {2: int(e.eval(2))}
        assert 0 < components[2] <= 2 ** (m - 2) * factorial(m - 1)
        for d, phi in cyclotomics.items():
            components[d] = abs(int(phi.resultant(e)))
            assert 0 < components[d] <= factorial(m - 1) ** phi.degree()
        certificates[m] = (a, r, components)

    checked = 0
    common_zero_orbits = Counter()
    small_order_zero_orbits = Counter()
    for p in map(int, primerange(5, prime_limit + 1)):
        orbits = {orbit(t_value, p) for t_value in range(2, p)}
        for m in range(2, min(weight_limit, p - 2) + 1):
            a, r, components = certificates[m]
            a_mod = Poly(a, modulus=p)
            for points in orbits:
                checked += 1
                if any(a_mod.eval(point) for point in points):
                    continue
                key = f"{'odd' if m % 2 else 'even'}/{len(points)} points"
                common_zero_orbits[key] += 1
                assert r % (p ** len(points)) == 0
                small_orders = {
                    order_at_most(t_value * pow(t_value - 1, -1, p) % p,
                                  p, order_limit)
                    for t_value in points
                } - {None}
                if small_orders:
                    small_order_zero_orbits[key] += 1
                    assert all(d >= 2 and components[d] % p == 0
                               for d in small_orders)

    assert {"odd", "even"} == {key.split("/")[0] for key in common_zero_orbits}
    assert {"odd", "even"} == {key.split("/")[0] for key in small_order_zero_orbits}
    sources = ("FIRST_CASE_CUMULANT_INCIDENCE.md",
               "FIRST_CASE_PAIRED_SPECTRUM.md",
               "FIRST_CASE_LOCAL_GLOBAL_PAIRING.md", Path(__file__).name)
    report = {
        "weight_limit": weight_limit,
        "order_limit": order_limit,
        "prime_limit": prime_limit,
        "weight_orbit_pairs_checked": checked,
        "common_zero_orbits": dict(sorted(common_zero_orbits.items())),
        "small_order_common_zero_orbits": dict(sorted(small_order_zero_orbits.items())),
        "input_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
                         for name in sources},
    }
    (ROOT / "first_case_cumulant_incidence_checks.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"{checked} finite weight/orbit pairs, "
          f"{sum(common_zero_orbits.values())} common-zero orbits, "
          f"{sum(small_order_zero_orbits.values())} with a small-order point")


if __name__ == "__main__":
    main()
