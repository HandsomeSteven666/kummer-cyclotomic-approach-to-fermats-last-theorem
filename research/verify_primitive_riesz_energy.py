"""Full-length primitive Riesz-energy transfer and genuine ideal controls.

The small asymptotic transfer cost is proved in the companion manuscript.
No global small-energy estimate or actual continued Hecke value is inferred.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb, factorial, isqrt
from pathlib import Path
import json

import numpy as np
from flint import arb, ctx
from sympy import divisors, primerange, primitive_root

from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_projected_ideal_counts import actual_A_ideal_counts
from verify_mellin_riesz_energy import actual_norm_gram, finite_actual_energy


ROOT = Path(__file__).resolve().parent


def actual_conjugate_factorizations():
    p, n, bound = 37, 36, 100000
    ds = [int(d) for d in divisors(n)]
    order = {r: next(d for d in ds if pow(r, d, p) == 1)
             for r in range(1, p)}
    primes = []
    for ell in primerange(2, bound+1):
        ell = int(ell)
        if ell == p:
            continue
        f = order[ell % p]
        if f > bound.bit_length() or ell**f > bound:
            continue
        if f == 1:
            xi = pow(int(primitive_root(ell)), (ell-1)//p, ell)
            A, B = [v[1] for v in circular_symbols(p, ell, xi, [-2, -4])]
            for b in range(1, p):
                primes.append((ell, b, ell, A*b % p, B*pow(b, 3, p) % p, f))
        else:
            assert f == 2 and ell == 73
            for b in range(n//f):
                primes.append((ell, b, ell**f, 0, 0, f))
    primes.sort(key=lambda r: (r[2], r[0], r[1]))
    lookup = {(r[0], r[1]): i for i, r in enumerate(primes)}
    conjugate = {i: lookup[r[0], (-r[1] % p) if r[-1] == 1 else r[1]]
                 for i, r in enumerate(primes)}
    assert all(conjugate[conjugate[i]] == i for i in conjugate)
    ideals = [()]
    ideals.extend((i,) for i in range(len(primes)))
    for i, left in enumerate(primes):
        if left[2]**2 > bound:
            break
        for j in range(i, len(primes)):
            if left[2]*primes[j][2] > bound:
                break
            ideals.append((i, j))
    assert primes[0][2] == 149 and 149**3 > bound
    assert len(ideals) == 13447 and len(primes) == 9522
    all_keys = set(ideals)
    full, primitive, extracted_only = {}, {}, Counter()
    removed = Counter()
    for key in ideals:
        exponents = Counter(key)
        extracted = Counter()
        for i in key:
            partner = conjugate[i]
            if partner == i:
                extracted[i] = exponents[i]
            else:
                m = min(exponents[i], exponents[partner])
                if m:
                    extracted[i] = extracted[partner] = m
        residual = tuple(sorted((exponents-extracted).elements()))
        ext_key = tuple(sorted(extracted.elements()))
        assert residual in all_keys and ext_key in all_keys
        norm = 1
        x = y = 0
        for i in key:
            norm *= primes[i][2]
            x = (x+primes[i][3]) % p
            y = (y+primes[i][4]) % p
        ext_norm = 1
        ext_x = ext_y = 0
        for i in ext_key:
            ext_norm *= primes[i][2]
            ext_x += primes[i][3]
            ext_y += primes[i][4]
        assert ext_x % p == ext_y % p == 0
        assert isqrt(ext_norm)**2 == ext_norm
        assert all(conjugate[i] != i and conjugate[i] not in residual
                   for i in residual)
        full.setdefault(norm, Counter())[x, y] += 1
        if not ext_key:
            primitive.setdefault(norm, Counter())[x, y] += 1
        else:
            assert residual == ()  # Verified finite-range property only.
            removed[norm] += 1
        if not residual:
            extracted_only[norm] += 1
    old, _ = actual_A_ideal_counts()
    assert full == old
    assert removed == Counter({5329: 18, 22201: 18, 49729: 18})
    assert extracted_only == Counter({1: 1, 5329: 18, 22201: 18, 49729: 18})
    reconstructed = {}
    for m, multiplicity in extracted_only.items():
        for norm, C in primitive.items():
            if m*norm <= bound:
                for x, count in C.items():
                    reconstructed.setdefault(m*norm, Counter())[x] += multiplicity*count
    assert reconstructed == full
    assert sum(sum(c.values()) for c in primitive.values()) == 13393
    assert sum(c[0, 0] for c in full.values()) == 91
    assert sum(c[0, 0] for c in primitive.values()) == 37
    assert primitive[21017] == Counter({(0, 0): 36})
    return full, primitive, {
        "p": p, "norm_limit": bound, "integral_ideals": len(ideals),
        "independent_conjugate_factorizations_checked": len(ideals),
        "primitive_ideals": 13393, "nonprimitive_ideals": 54,
        "removed_by_norm": dict(removed),
        "actual_zero_Artin_ideals_before_after": [91, 37],
        "primitive_prime_norm_zero_class": {"ell": 21017, "prime_ideals": 36},
        "full_coefficient_convolution_independently_verified": True}


def operator_prefix_bounds(primes, limit=1000000):
    ctx.prec = 192
    u = arb(6)/5
    records = []
    for p in (37, 631, 89209):
        h = (p-1)//2
        ds = [int(f) for f in divisors(h)]
        orders = {}
        logZ, logM = arb(0), arb(0)
        terms = 0
        for ell in primes:
            if ell == p:
                continue
            residue = ell % p
            if residue not in orders:
                orders[residue] = next(
                    f for f in ds if pow(residue, f, p) in (1, p-1))
            f = orders[residue]
            x = (-u*f*arb(ell).log()).exp()
            logZ -= (h//f)*(-x).log1p()
            logM += (h//f)*x.log1p()
            terms += 1
        tail1 = (2*u*arb(limit)**(1-u)
                 /((u-1)*(arb(limit)/p).log()*(1-arb(limit)**(-u))))
        tail2 = sum((arb(h)/f*arb(limit)**(1-u*f)
                     /((u*f-1)*(1-arb(limit)**(-u*f)))
                    for f in ds if f >= 2), arb(0))
        logZupper, logMupper = logZ+tail1+tail2, logM+tail1+tail2
        assert logZupper > logZ > logM > 0
        assert logMupper > logM
        Z, M = logZupper.exp(), logMupper.exp()
        # Exact unit Riesz norm on the chosen sigma line.
        b0 = ((u.gamma()*arb(2*p+1).gamma()
               /(u+2*p+1).gamma())).sqrt()
        forward = Z+(Z-1)*b0
        backward = M+(M-1)*b0
        target_lambda_cost = -2*(1-arb(p)**(-arb(3)/5)).log()
        records.append({"p": p, "u": "6/5", "rational_prime_prefix": limit,
                        "Euler_prefix_rational_primes": terms,
                        "log_Z_prefix_lower_interval": str(logZ),
                        "log_Z_complete_upper_interval": str(logZupper),
                        "log_M_prefix_lower_interval": str(logM),
                        "log_M_complete_upper_interval": str(logMupper),
                        "BT_degree_one_tail_upper": str(tail1),
                        "higher_residue_degree_tail_upper": str(tail2),
                        "unit_Riesz_norm_interval": str(b0),
                        "forward_log_energy_cost_upper": str(2*forward.log()),
                        "backward_log_energy_cost_upper": str(2*backward.log()),
                        "extra_p_local_target_log_cost_upper": str(target_lambda_cost),
                        "is_a_critical_strip_Hecke_value": False})
    return records


def convolve_dilations(coefficients, scales, H):
    out = Counter()
    for m, a in coefficients.items():
        for q, b in scales.items():
            if m*q < H:
                out[m*q] += a*b
    return Counter({m: a for m, a in out.items() if a})


def rational_energy(coefficients, k, H):
    # sigma=1 makes this finite Riesz energy exactly rational.
    answer = Q(0)
    for m, a in coefficients.items():
        for n, b in coefficients.items():
            B = max(m, n)
            if B >= H:
                continue
            kernel = sum(
                (Q((-1)**(i+j)*comb(k, i)*comb(k, j)*m**i*n**j, 2+i+j)
                 *(Q(1, B**(2+i+j))-Q(1, H**(2+i+j)))
                 for i in range(k+1) for j in range(k+1)), Q(0))
            answer += a*b*kernel
    assert answer >= 0
    return answer


def exact_causal_operator_models():
    records = []
    Z, M = Q(3, 2), Q(25, 18)
    inverse = {1: 1, 4: -1, 9: -1, 36: 1}
    for k, H in product((1, 2), (20, 80, 300)):
        scales = Counter()
        a = 1
        while a < H:
            b = a
            while b < H:
                scales[b] += 1
                b *= 9
            a *= 4
        P = Counter({1: 1, 2: 3, 5: -2, 7: 1})
        R = convolve_dilations(P, scales, H)
        recovered = convolve_dilations(R, inverse, H)
        assert recovered == Counter({m: a for m, a in P.items() if m < H})
        U, Qprim = Counter(R), Counter(P)
        U[1] -= 1
        Qprim[1] -= 1
        Ef, Ep = rational_energy(U, k, H), rational_energy(Qprim, k, H)
        assert 1+Ef <= (2*Z-1)**2*(1+Ep)
        assert 1+Ep <= (2*M-1)**2*(1+Ef)
        records.append({"k": k, "H": H, "sigma": 1,
                        "exact_original_energy": str(Ef),
                        "exact_primitive_energy": str(Ep),
                        "causal_inverse_and_both_augmented_bounds": True})
    # The common baseline cannot be omitted: primitive remainder zero.
    H = 80
    scales = {4**a*9**b: 1 for a in range(4) for b in range(3) if 4**a*9**b < H}
    common = Counter(scales)
    common[1] -= 1
    assert rational_energy(common, 1, H) > 0
    return {"models": records, "baseline_omission_negative_control": True,
            "models_are_actual_cyclotomic_ideal_data": False}


def actual_energy_transfer(full, primitive):
    norms, G, means, checks = actual_norm_gram(full)
    # Keep an empty zero row temporarily to check exact covariance identities.
    padded = {m: Counter(primitive.get(m, {})) for m in full}
    pnorms, PG, pmeans, pchecks = actual_norm_gram(padded)
    assert norms == pnorms
    n2 = 36*36
    mn, pmn = (np.array([int(q*n2) for q in x], dtype=np.int64)
               for x in (means, pmeans))
    ext = np.array([18 if m in (5329, 22201, 49729) else 0 for m in norms],
                   dtype=np.int64)
    assert np.array_equal(pmn, mn-n2*ext)
    assert np.array_equal(PG, G-np.outer(ext, mn)-np.outer(mn, ext)+n2*np.outer(ext, ext))
    assert np.array_equal(n2*G-np.outer(mn, mn), n2*PG-np.outer(pmn, pmn))
    active = [i for i, m in enumerate(pnorms) if sum(padded[m].values()) > 0]
    pnorms = [pnorms[i] for i in active]
    PG = PG[np.ix_(active, active)]
    pmeans = [pmeans[i] for i in active]
    rows = []
    for k in (1, 2, 37):
        before = finite_actual_energy(norms, G, means, k)
        after = finite_actual_energy(pnorms, PG, pmeans, k)
        ctx.prec = 192
        assert arb(before["centered_variance_energy_interval"]).overlaps(
            arb(after["centered_variance_energy_interval"]))
        rows.append({"k": k, "norm_limit": 100000,
                     "full": before, "primitive": after,
                     "centered_variance_exactly_equal_from_integer_Gram": True,
                     "unconditional_global_energy_smallness_inferred": False})
    return {"nonzero_norm_blocks_before_after": [len(norms), len(pnorms)],
            "independent_primitive_cyclotomic_controls": pchecks,
            "all_norm_centered_Gram_entries_equal": True,
            "energy_comparisons": rows}


def main():
    full, primitive, factorizations = actual_conjugate_factorizations()
    models = exact_causal_operator_models()
    energy = actual_energy_transfer(full, primitive)
    primes = [int(p) for p in primerange(2, 1000001)]
    operator_bounds = operator_prefix_bounds(primes)
    report = {
        "fresh_actual_conjugate_ideal_factorizations": factorizations,
        "exact_causal_dilation_and_inverse_models": models,
        "actual_full_and_primitive_Riesz_energies": energy,
        "complete_operator_constant_Euler_bounds": operator_bounds,
        "proved_in_companion_manuscript": {
            "all_length_causal_dilation_energy_bounds": True,
            "uniform_augmented_log_energy_equivalence": True,
            "sigma_three_fifths_cost_O_p_minus_one_fifth_plus_eta": True,
            "p_local_pure_target_normalization_preserved": True,
            "finite_primitive_energy_replaces_original_detection_input": True},
        "all_zero_Artin_ideals_assumed_nonprimitive": False,
        "primitive_quotient_assigned_original_Hecke_FE": False,
        "actual_full_H_primitive_energy_computed": False,
        "required_uniform_small_primitive_energy_bound_proved": False,
        "actual_detection_Hecke_values_or_zeros_computed": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False}
    sources = ["PRIMITIVE_RIESZ_ENERGY_NEAR_IDENTITY.md",
               "verify_primitive_riesz_energy.py",
               "MELLIN_UNITARITY_AND_FINITE_RIESZ_ENERGY.md",
               "mellin_riesz_energy_checks.json", "verify_mellin_riesz_energy.py",
               "RIESZ_COUNTS_AND_SHARP_DUAL_OBSTRUCTIONS.md",
               "riesz_counts_checks.json",
               "PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md",
               "primitive_ideal_unit_sieve_checks.json",
               "verify_projected_ideal_counts.py",
               "verify_second_case_sparse_dilation_seed.py",
               "FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
               "UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md"]
    report["source_sha256"] = {
        name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    (ROOT/"primitive_riesz_energy_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({
        "actual_factorizations_checked": factorizations[
            "independent_conjugate_factorizations_checked"],
        "primitive_ideals": factorizations["primitive_ideals"],
        "zero_Artin_classes_before_after":
            factorizations["actual_zero_Artin_ideals_before_after"],
        "actual_primitive_energy_intervals": [
            r["primitive"]["full_finite_Riesz_energy_interval"]
            for r in energy["energy_comparisons"]],
        "uniform_global_primitive_energy_smallness_proved": False,
        "full_FLT_proved": False}))


if __name__ == "__main__":
    main()
