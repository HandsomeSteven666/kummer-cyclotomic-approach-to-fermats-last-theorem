"""Linear-sized regular unit blocks and unavoidable pure-target Fourier mass.

Class-number formulas and finite group identities are partial inputs only.
Neither the bulk Hecke bound nor the pure-target bound is established.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb, gcd, isqrt
from pathlib import Path
import json

from flint import arb, acb, ctx, fmpz_poly
from sympy import bernoulli, n_order, primerange, primitive_root

from verify_second_case_involution_descent import bernoulli_indices

ROOT = Path(__file__).resolve().parent


def ar(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def trial_prime(p):
    assert p >= 2 and all(p % d for d in range(2, isqrt(p)+1))


def regular_partition(p):
    J = set(bernoulli_indices(p))
    buckets = defaultdict(list)
    value = 4 % p
    for k in range(2, p-1, 2):
        if k not in J:
            buckets[value].append(k)
        value = value*4 % p
    blocks = [[], []]
    for value, weights in sorted(buckets.items(), key=lambda x: (-len(x[1]), x[0])):
        index = 0 if len(blocks[0]) <= len(blocks[1]) else 1
        blocks[index].extend(weights)
    for block in blocks:
        block.sort()
    A, B = blocks
    bmax, d, n = max(map(len, buckets.values())), int(n_order(4, p)), p-1
    assert set(A).isdisjoint(B) and set(A+B) == set(range(2, p-1, 2))-J
    assert {pow(2, k, p) for k in A}.isdisjoint(pow(2, k, p) for k in B)
    assert abs(len(A)-len(B)) <= bmax
    assert bmax <= ((n//2-1)+d-1)//d
    assert min(len(A), len(B)) >= max(2, n//8)
    assert 4*len(J) < n
    assert p < 4**d
    row = {"p": p, "irregular_indices": sorted(J),
           "all_regular_unit_dimension": len(A)+len(B),
           "block_dimensions": [len(A), len(B)],
           "guaranteed_floor_p_minus_one_over_eight": n//8,
           "order_of_four": d, "number_of_buckets": len(buckets),
           "maximum_bucket_size": bmax,
           "cross_block_values_disjoint": True,
           "full_partition_sha256": sha256(
               json.dumps([A, B], separators=(",", ":")).encode()).hexdigest()}
    if p < 47:
        row["all_regular_weights_and_actual_partition"] = [A, B]
    return row


def class_number_controls():
    rows = []
    for p in (5, 7, 13, 37, 59, 67, 101, 631):
        trial_prime(p)
        n, h, g = p-1, (p-1)//2, int(primitive_root(p))
        half = [pow(g, j, p) for j in range(h)]
        coefficients = [2*a-p for a in half]
        odd_roots = fmpz_poly([1]+[0]*(h-1)+[1])
        resultant = abs(int(odd_roots.resultant(fmpz_poly(coefficients))))
        denominator = (2*p)**(h-1)
        assert resultant % denominator == 0
        hminus = resultant//denominator
        J = bernoulli_indices(p)
        assert hminus > 0 and hminus % (p**len(J)) == 0
        # Exact odd-character Parseval identity, requiring no floating evaluation.
        parseval = h*sum(x*x for x in coefficients)
        assert parseval*12 == n*n*p*(p-2)
        # Fourth powers eliminate fractional exponents in the Hadamard bound.
        assert hminus**4*(24*p)**n <= (2*p)**4*(n*(p-2))**n
        assert (2*p)**4 < 24**n and hminus**4 < p**n
        rows.append({"p": p, "primitive_root": g, "odd_Fourier_resultant": str(resultant),
                     "exact_relative_class_number": str(hminus),
                     "irregular_indices": J,
                     "p_to_index_divides_hminus": True,
                     "exact_odd_Parseval_square_sum": str(parseval),
                     "Hadamard_bound_checked_after_fourth_power": True})
    # Exact starting point and an elementary derivative inequality prove the
    # analytic large-p threshold used in the dimension theorem.
    assert 3**46 > 2**46*94**4
    assert Q(1, 3) > Q(4, 47)
    return rows


def small_Bernoulli_bases(table):
    rows = []
    for p in (13, 17, 19, 23, 29, 31, 37, 41, 43):
        residues = []
        for k in range(2, p-1, 2):
            b = bernoulli(k)
            value = int(b.p)*pow(int(b.q), -1, p) % p
            residues.append([k, value])
        assert [k for k, value in residues if value == 0] == table[p]["irregular_indices"]
        rows.append({"p": p, "independent_exact_Bernoulli_residues": residues,
                     "actual_block_dimensions": table[p]["block_dimensions"]})
    return rows


def sparse_controls(row):
    ctx.prec = 192
    p, dimensions = row["p"], row["block_dimensions"]
    mstar = min(dimensions)
    log_upper = arb(16).log()+mstar*(arb(2).log()-arb(p).log()/2)
    out = {"p": p, "block_dimensions": dimensions,
           "log_total_low_support_weight_upper": str(log_upper),
           "total_low_support_weight_upper": str(log_upper.exp()),
           "pure_target_original_weight": "1",
           "total_nontrivial_support_weight": "7"}
    if p <= 631:
        probabilities = []
        for m in dimensions:
            numerator = sum(comb(m, s)*(p-1)**s for s in range(1, m//2+1))
            epsilon = Q(numerator, p**m-1)
            assert ar(epsilon) <= 2*(2/arb(p).sqrt())**m
            probabilities.append(epsilon)
        ea, eb = probabilities
        exact_weight = 4*(ea+eb)-2*ea*eb
        assert ar(exact_weight) < log_upper.exp()
        out["exact_low_support_probabilities"] = [str(q) for q in probabilities]
        out["exact_total_low_support_weight"] = str(exact_weight)
    return out


def pure_target_Fourier_models():
    rows = []
    for p, action, target_orbit_only in ((5, 1, False), (7, 3, True), (13, 3, True)):
        target_orbit = {pow(t, action, p) for t in range(1, p)}
        values = {}
        hist = Counter()
        for x in product(range(p), repeat=3):
            allowed = x[0] in target_orbit if target_orbit_only else x[0] != 0
            value = int(allowed and x[1] != 0 and x[2] != 0)
            values[x] = value
            hist[x[0]] += value
        for x, value in values.items():
            for t in range(1, p):
                tx = (x[0]*pow(t, action, p) % p, x[1]*t % p,
                      x[2]*pow(t, 3, p) % p)
                assert values[tx] == value
        total = sum(values.values())
        assert total and hist[0] == 0
        phi, polynomials = fmpz_poly([1]*p), []
        for a in range(1, p):
            c = [0]*p
            for x0, multiplicity in hist.items():
                c[-a*x0 % p] += multiplicity
            polynomials.append(fmpz_poly(c) % phi)
        assert sum(polynomials, fmpz_poly([])) == fmpz_poly([-total])
        ctx.prec = 256
        zeta = (acb(0, 2*arb.pi()/p)).exp()
        mass = arb(0)
        for poly in polynomials:
            value = acb(0)
            for c in reversed(poly.coeffs()):
                value = value*zeta+int(c)
            assert value.is_finite()
            mass += abs(value)/total
        if not target_orbit_only:
            assert all(poly.degree() == 0 and poly[0] == -total//(p-1)
                       for poly in polynomials)
            assert mass.overlaps(arb(1))
        else:
            assert mass > 1
        support_sums, total_mass = {}, None
        if p <= 7:
            sums = {mask: fmpz_poly([]) for mask in range(1, 8)}
            total_mass = arb(0)
            positive = [(x, value) for x, value in values.items() if value]
            for a in product(range(p), repeat=3):
                mask = sum((1 << i) for i in range(3) if a[i])
                if mask == 0:
                    continue
                counts = [0]*p
                for x, value in positive:
                    counts[-sum(ai*xi for ai, xi in zip(a, x)) % p] += value
                poly = fmpz_poly(counts) % phi
                sums[mask] += poly
                value = acb(0)
                for c in reversed(poly.coeffs()):
                    value = value*zeta+int(c)
                assert value.is_finite()
                total_mass += abs(value)/total
            for mask, poly in sums.items():
                expected = (-1)**mask.bit_count()*total
                assert poly == fmpz_poly([expected])
                support_sums[str(mask)] = expected
            if not target_orbit_only:
                assert total_mass.overlaps(arb(7))
            else:
                assert total_mass > 7
        rows.append({"p": p, "target_action_exponent": action,
                     "nonnegative_conjugacy_invariant_detector": True,
                     "target_nonzero_but_single_orbit_only": target_orbit_only,
                     "detector_total": total,
                     "exact_sum_of_target_axis_Fourier_numerators": -total,
                     "normalized_target_axis_absolute_mass": str(mass),
                     "exact_Fourier_numerator_sum_by_nonempty_block_support": support_sums,
                     "total_normalized_nontrivial_absolute_mass":
                         None if total_mass is None else str(total_mass),
                     "actual_number_field_or_Fermat_state_claimed": False})
    return rows


def actual_target_orbits():
    rows = []
    for p, k in ((37, 32), (631, 80), (631, 226), (89209, 44606)):
        assert k in bernoulli_indices(p)
        n, exponent = p-1, (1-k) % (p-1)
        orbit = {pow(t, exponent, p) for t in range(1, p)}
        stabilizer = gcd(exponent, n)
        assert len(orbit)*stabilizer == n
        rows.append({"p": p, "target_weight": k,
                     "target_Artin_action_exponent": exponent,
                     "nonzero_power_orbit_length": len(orbit),
                     "number_of_nonzero_power_orbits": stabilizer,
                     "one_L_function_after_Galois_transport": stabilizer == 1,
                     "actual_continued_L_values_or_zeros_computed": False})
    return rows


def main():
    classes = class_number_controls()
    selected = (13, 17, 19, 23, 29, 31, 37, 41, 43, 127, 631, 8191, 89209, 131071)
    table = {}
    scan_count, smallest_margin = 0, None
    for p in primerange(13, 10001):
        row = regular_partition(int(p))
        scan_count += 1
        margin = min(row["block_dimensions"])-row["guaranteed_floor_p_minus_one_over_eight"]
        smallest_margin = margin if smallest_margin is None else min(smallest_margin, margin)
        if p in selected:
            table[int(p)] = row
    for p in selected:
        if p not in table:
            trial_prime(p)
            table[p] = regular_partition(p)
    bases = small_Bernoulli_bases(table)
    sparse = [sparse_controls(table[p]) for p in selected]
    Fourier = pure_target_Fourier_models()
    targets = actual_target_orbits()
    sources = [
        "LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md",
        "verify_linear_unit_blocks.py",
        "PRINCIPAL_RAY_CHARACTERS_AND_IDEAL_CLASS_COUNTS.md",
        "principal_ray_character_checks.json",
        "UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md",
        "unit_block_detector_checks.json",
        "verify_second_case_involution_descent.py",
        "RIESZ_CORRELATION_KERNEL_AND_LOCAL_ARTIN_COUNTS.md",
        "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
        "REAL_KUMMER_ROOT_NUMBERS_AND_ANALYTIC_CENTERING.md",
        "FERMAT37_RECONSTRUCTION.md",
    ]
    report = {
        "classical_relative_class_number_and_exact_Hadamard_controls": classes,
        "actual_regular_partition_scan": {
            "prime_range": [13, 10000], "primes_checked": scan_count,
            "smallest_dimension_minus_guarantee": smallest_margin,
            "finite_scan_is_the_proof_of_all_prime_dimension_theorem": False},
        "actual_selected_regular_unit_partitions": [table[p] for p in selected],
        "independent_small_Bernoulli_base_cases": bases,
        "actual_low_support_weight_controls": sparse,
        "pure_target_axis_nonnegative_detector_Fourier_models": Fourier,
        "actual_irregular_target_Galois_orbits": targets,
        "source_review": {
            "url": "https://arxiv.org/abs/2007.02623v1",
            "authors": ["Stephane R. Louboutin", "Marc Munsch"],
            "title": "Second moment of Dirichlet L-functions, character sums over subgroups, and upper bounds on relative class numbers",
            "version": "v1, July 2020", "primary_pages_read": [1, 2, 3, 4, 5],
            "classical_p_over_24_bound_rederived_here": True,
            "Dirichlet_L_one_moments_used_as_Kummer_critical_strip_moments": False},
        "proved_in_companion_manuscript": {
            "all_prime_linear_regular_blocks_with_cross_value_separation": True,
            "each_block_dimension_at_least_max_two_floor_p_minus_one_over_eight": True,
            "total_character_support_weight_remains_seven": True,
            "low_support_actual_log_mass_superpolynomially_suppressed": True,
            "any_nonnegative_target_detector_pure_target_mass_at_least_one": True,
            "minimum_total_nontrivial_character_mass_for_three_nonzero_blocks_is_seven": True,
            "faithful_target_has_no_distinct_L_function_average": True},
        "required_bulk_Hecke_mass_bound_proved": False,
        "required_pure_target_Hecke_mass_bound_proved": False,
        "norm_shell_cancellation_deduced_from_linear_block_dimension": False,
        "new_continuous_exponent_range": False, "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT/"linear_unit_block_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"actual_primes_partitioned": scan_count,
                      "selected_large_primes": [89209, 131071],
                      "class_numbers_checked": len(classes),
                      "pure_target_models": len(Fourier),
                      "large_dimensions": {p: table[p]["block_dimensions"] for p in (37, 631, 8191, 89209, 131071)},
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()
