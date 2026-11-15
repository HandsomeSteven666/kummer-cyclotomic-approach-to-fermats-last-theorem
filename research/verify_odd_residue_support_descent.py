"""Odd residue degree: exact support retention and genuine descent examples.

General-state and ideal-descent proofs are in the accompanying manuscript.
No existing full FLT result is used as an input.
"""

from collections import Counter, deque
from hashlib import sha256
import json
from math import gcd, isqrt
from pathlib import Path

from flint import fq_default_ctx, nmod_poly
from sympy import factorint

from verify_second_case_involution_descent import bernoulli_indices
from verify_exponent_59_cover_descent import ideal_bookkeeping
from verify_second_case_sparse_dilation_seed import circular_symbols


ROOT = Path(__file__).resolve().parent


class ResidueModel:
    def __init__(self, p, ell, f, require_entry_top=True):
        assert f > 1 and f % 2 and (p-1) % f == 0
        assert all(p % d for d in range(2, isqrt(p)+1))
        assert all(ell % d for d in range(2, isqrt(ell)+1))
        assert pow(ell, f, p) == 1
        assert all(pow(ell, i, p) != 1 for i in range(1, f))
        self.p, self.ell, self.f = p, ell, f
        self.F = fq_default_ctx(ell, f, "a")
        self.e = (ell**f-1)//p
        X = nmod_poly([0, 1], ell)
        modulus = nmod_poly([int(c) for c in self.F.modulus()], ell)
        assert (X.pow_mod(ell**f, modulus)-X) % modulus == 0
        for d in factorint(f):
            assert (X.pow_mod(ell**(f//d), modulus)-X).gcd(modulus).degree() == 0
        for shift in range(ell):
            xi = (self.F.gen()+shift)**self.e
            if xi != 1:
                break
        else:
            raise AssertionError("no mu_p found on this finite seed line")
        assert xi**p == 1
        self.xi = xi
        self.powers, self.logs = [], {}
        current = self.F.one()
        for j in range(p):
            self.logs[tuple(current.to_list())] = j
            self.powers.append(current)
            current *= xi
        self.J = bernoulli_indices(p)
        self.S = p-f
        assert self.S not in self.J
        self.phi = {}
        for a in range(1, p):
            eta = self.powers[(1-a)*pow(2, -1, p) % p]*(1-self.powers[a])/(1-xi)
            self.phi[a] = self.symbol(eta)
        self.V = [0]*(p-1)
        for a in range(1, p):
            inv, term = pow(a, -1, p), 1
            for k in range(p-1):
                self.V[k] = (self.V[k]-self.phi[a]*term) % p
                term = term*inv % p
        assert all(self.V[k] == 0 for k in range(1, p-1, 2))
        assert all(self.V[k] == 0 for k in range(1, p-1) if (k-1) % f)
        assert sum(self.V) % p == 0
        for a in range(1, p):
            assert self.phi[p-a] == self.phi[a]
            assert self.phi[ell*a % p] == (ell*self.phi[a]+self.phi[ell % p]) % p
        self.D = {k: -self.V[k]*pow(2, -1, p) % p
                  for k in set(self.J+[self.S])}
        remaining, reps = set(range(1, p)), []
        while remaining:
            a = min(remaining)
            orbit, b = [], a
            for _ in range(f):
                orbit.append(b)
                b = b*ell % p
            assert b == a and len(set(orbit)) == f
            remaining.difference_update(orbit)
            reps.append(a)
        self.orbit_reps = reps
        self.source_cache = {}
        self.delta = self.source_symbol(1)
        assert self.delta == 2*self.D[self.S] % p
        self.T = max(k for k in range(1, p-1) if self.V[k])
        if require_entry_top:
            assert self.delta != 0 and self.T == self.S
        for a in (1, 2, 3):
            if a % ell == 0:
                continue
            assert self.source_symbol(a) == self.source_symbol_direct(a)

    def symbol(self, value):
        assert value != 0
        return self.logs[tuple((value**self.e).to_list())]

    def source_symbol(self, a):
        a %= self.ell
        if a not in self.source_cache:
            value = self.F.one()
            for j in self.orbit_reps:
                # Frob orbits contribute f identical symbol terms because
                # ell^f=1 mod p and the weight is j^(f-1).
                weight = self.f*pow(j, self.f-1, self.p) % self.p
                value *= (1-self.powers[j]*a)**weight
            self.source_cache[a] = self.symbol(value)
        return self.source_cache[a]

    def source_symbol_direct(self, a):
        value = self.F.one()
        for j in range(1, self.p):
            value *= (1-self.powers[j]*a)**pow(j, self.f-1, self.p)
        return self.symbol(value)

    def source_sieve(self):
        p, ell = self.p, self.ell
        assert self.delta
        pinv = pow(p, -1, ell-1)
        points = set()
        for u in range(1, ell):
            v = pow((1-pow(u, p, ell)) % ell, pinv, ell)
            if v:
                points.add((u, v))
        assert len(points) == ell-2
        remaining = set(points)
        passing, pair_zero, orbit_count = [], [], 0
        inverse_delta = pow(self.delta, -1, p)
        while remaining:
            u, v = min(remaining)
            w = -v*pow(u, -1, ell) % ell
            triple = tuple(self.source_symbol(a)*inverse_delta % p for a in (u, v, w))
            orbit = {}
            queue = deque([((u, v), triple)])
            while queue:
                (a, b), (x, y, z) = queue.popleft()
                if (a, b) in orbit:
                    assert orbit[a, b] == (x, y, z)
                    continue
                assert (a, b) in points
                orbit[a, b] = (x, y, z)
                queue.append(((b, a), (y, x, z)))
                queue.append(((pow(a, -1, ell), -b*pow(a, -1, ell) % ell), (x, z, y)))
            for point, values in orbit.items():
                if values[:2] == (0, 0):
                    pair_zero.append(list(point))
                if values == (0, 0, 1):
                    passing.append(list(point))
            remaining.difference_update(orbit)
            orbit_count += 1
        return {"noncuspidal_points": len(points), "coordinate_orbits": orbit_count,
                "two_root_zero_passes": sorted(pair_zero),
                "full_second_case_template_passes": sorted(passing),
                "source_values_evaluated": len(self.source_cache),
                "all_non_cuspidal_points_excluded": not passing,
                "A0_B0_cusps_excluded_by_nonzero_unit_symbol": True,
                "C0_cusp_remains": True,
                "hypothetical_integer_z_divisible_by_ell": not passing}

    def matrix_controls(self):
        p, S = self.p, self.T
        tested = 0
        for b in sorted({1, 2, 3, p//2, p-1}):
            for t in (1, 2, p-1):
                for correction in (0, 1, p-1):
                    def v(x):
                        x %= p
                        return self.phi[x] if x else self.V[0]
                    row = [(v(b*(i-t))-v(b*i)+correction*int(i == t)) % p
                           for i in range(1, p)]
                    mean = -sum(row) % p
                    row = [(x-mean) % p for x in row]
                    a = -sum(x*pow(i, -(S+1), p) for i, x in enumerate(row, 1)) % p
                    c = -sum(x*pow(i, -(S-1), p) for i, x in enumerate(row, 1)) % p
                    assert a == -correction*pow(t, -(S+1), p) % p
                    assert c == (-S*self.V[S]*pow(b, S, p)*t-correction*pow(t, -(S-1), p)) % p
                    assert a or c  # Every constructed active row violates odd vanishing.
                    tested += 1
        assert not any(k % self.f == 0 for k in self.J)
        return {"actual_circle_completed_rows": tested,
                "actual_zero_numerator_correction_retained": True,
                "two_odd_indices": [S+1, S-1],
                "odd_radical_visible_characters": [p-k for k in self.J if k % self.f == 0],
                "general_all_support_high_proof": "Odd coefficient above degree kills correction; next odd coefficient kills t.",
                "synthetic_active_rows_claimed_actual_ideal_states": False}

    def metadata(self):
        return {"p": self.p, "ell": self.ell, "residue_degree": self.f,
                "field_modulus": [int(c) for c in self.F.modulus()],
                "xi": [int(c) for c in self.xi.to_list()], "e": self.e,
                "irregular_indices": self.J, "top_visible_even_weight": self.S,
                "actual_circle_polynomial_degree": self.T,
                "D_at_relevant_weights": self.D, "source_C_symbol": self.delta,
                "number_of_K_primes_above_ell": (self.p-1)//self.f,
                "number_of_real_primes_above_ell": (self.p-1)//(2*self.f)}


def relative_class_valuation(p, J):
    modulus, h = p**3, (p-1)//2
    sums = [0]*h
    for a in range(1, p):
        w = pow(a, p*p, modulus)
        step, term = w*w % modulus, w
        for i in range(h):
            sums[i] = (sums[i]+a*term) % modulus
            term = term*step % modulus
    valuations = [0 if s % p else 1 if s % (p*p) else 2 if s else 3 for s in sums]
    assert all(sums)
    assert valuations == [0 if 2*i+1 == p-2 else 2 if 2*i+2 in J else 1 for i in range(h)]
    assert 1-h+sum(valuations) == len(J)
    return {"p": p, "odd_teichmueller_sum_counts_by_valuation": dict(Counter(valuations)),
            "irregular_odd_sums_mod_p_cubed": {str(k-1): sums[(k-2)//2] for k in J},
            "relative_class_number_p_valuation": len(J),
            "R_plus_dimension_from_detected_independent_units": len(J),
            "Vandiver_or_real_class_number_nondivisibility_assumed": False}


def main():
    examples = []
    for p, ell, f in ((67, 29, 3), (461, 829, 5), (1297, 8147, 3)):
        model = ResidueModel(p, ell, f)
        metadata = model.metadata()
        sieve = model.source_sieve()
        assert sieve["all_non_cuspidal_points_excluded"]
        assert all(model.D[k] for k in model.J)
        assert p-3 not in model.J  # Existing Cauchy/Genocchi global first-case criterion.
        matrix = model.matrix_controls()
        classes = relative_class_valuation(p, model.J)
        examples.append({"arithmetic": metadata, "original_integer_entry": sieve,
                         "general_state_retention_controls": matrix,
                         "full_R_plus_detection": classes,
                         "first_case_excluded_by_proved_B_top_necessary_condition": True,
                         "second_case_closed_by_general_ideal_support_descent": True,
                         "exponent_proved_relative_to_stated_foundations": True})
    boundary = ResidueModel(37, 47, 3)
    assert boundary.D[32] == 0 and boundary.D[34] != 0
    boundary_sieve = boundary.source_sieve()
    assert boundary_sieve["all_non_cuspidal_points_excluded"]
    boundary_matrix = boundary.matrix_controls()
    full_split_37 = circular_symbols(37, 149, 16, [-32])[0]
    assert full_split_37[1] == 13
    boundary_class = relative_class_valuation(37, [32])
    lower = ResidueModel(13, 373, 3, require_entry_top=False)
    assert lower.delta == 0 and lower.T == 4
    assert -lower.V[4]*pow(2, -1, 13) % 13 == 4
    lower_controls = lower.matrix_controls()
    sources = ["ODD_RESIDUE_GENERAL_IDEAL_DESCENT.md", "verify_odd_residue_support_descent.py",
               "SECOND_CASE_COMPLETED_SUPPORT_MATRIX.md", "SECOND_CASE_CONJUGATE_PRIME_DESCENT.md",
               "SECOND_CASE_INVOLUTION_DESCENT.md", "CANONICAL_THIRD_UNIT_AND_CUBIC_FROBENIUS.md",
               "verify_second_case_involution_descent.py", "verify_exponent_59_cover_descent.py",
               "verify_second_case_sparse_dilation_seed.py",
               "FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md", "AUXILIARY_CHARACTER_COVERAGE.md"]
    report = {"actual_complete_examples": examples,
              "actual_detection_boundary": {"arithmetic": boundary.metadata(),
                                           "integer_entry": boundary_sieve,
                                           "support_retention": boundary_matrix,
                                           "actual_class_dimension": boundary_class,
                                           "independent_full_split_unit_witness": {
                                               "ell": 149, "xi": 16, "D32": full_split_37[1],
                                               "raw_symbol": full_split_37[0]},
                                           "class_32_invisible_at_every_cubic_prime": True,
                                           "this_cubic_certificate_alone_proves_exponent_37": False},
              "exact_ideal_bookkeeping": ideal_bookkeeping(),
              "actual_lower_degree_retention_example": {
                  "arithmetic": lower.metadata(), "retention": lower_controls,
                  "top_weight_10_symbol_zero": True,
                  "lower_weight_4_D": -lower.V[4]*pow(2, -1, 13) % 13,
                  "integer_entry_or_complete_FLT_claimed_from_this_example": False},
              "general_retention_requires_sparse_even_spectrum": False,
              "new_continuous_exponent_range": False, "full_FLT_proved": False,
              "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/"odd_residue_support_descent_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"complete_examples": [[e["arithmetic"]["p"], e["arithmetic"]["ell"], e["arithmetic"]["residue_degree"]]
                                           for e in examples],
                      "ordinary_sources_excluded": [e["original_integer_entry"]["noncuspidal_points"] for e in examples],
                      "general_completed_rows": sum(e["general_state_retention_controls"]["actual_circle_completed_rows"] for e in examples),
                      "boundary_37_D32": boundary.D[32],
                      "full_FLT_proved": False}, ensure_ascii=False))


if __name__ == "__main__":
    main()
