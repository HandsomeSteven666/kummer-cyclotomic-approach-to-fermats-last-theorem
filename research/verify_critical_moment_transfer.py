"""Uniform cyclotomic coefficient preprocessing; no oscillatory mean bound.

Arb intervals check finite analytic prefixes. Integer identities are verified
on every p-free ideal of Q(zeta_37) through norm 100000, independently enumerated.
"""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb, isqrt, prod
from pathlib import Path
import json

from flint import arb, ctx
from sympy import divisors, primerange


ROOT = Path(__file__).resolve().parent


def parameters(p):
    m = p.bit_length()
    b = m.bit_length()-1
    L = (m+b-1)//b
    assert 2 <= L <= m
    assert p <= 2**m <= (2**b)**L <= m**L
    assert (p-1).bit_length()-1 == m-1
    return m, L


def explicit_R(p):
    m, L = parameters(p)
    return arb(p-1)/(p-2)*(10+4*arb(m).log()+L-2+arb(2)/p
            +((arb(m-1)/(L-1)).log())/2+arb(m)/(2*(L-1))+arb(3)/m)


def interval_prefix_checks():
    ctx.prec = 160
    records = []
    primes = [int(ell) for ell in primerange(2, 10001)]
    for p in (7, 13, 37, 67, 631, 89209):
        h = (p-1)//2
        ds = [int(f) for f in divisors(h)]
        m, L = parameters(p)
        u = arb(m+1)/m
        logarithm = arb(0)
        Ssmall, Shigh = Q(0), Q(0)
        Ssplit = arb(0)
        prefix_prime_ideals = 0
        for ell in primes:
            if ell == p:
                continue
            f = next(f for f in ds if pow(ell, f, p) in (1, p-1))
            if f > (10000).bit_length():
                continue
            norm = ell**f
            if norm > 10000:
                continue
            assert norm >= p-1
            multiplicity = h//f
            prefix_prime_ideals += multiplicity
            logarithm -= multiplicity*(1-arb(norm)**(-u)).log()
            if f == 1:
                Ssplit += multiplicity*arb(norm)**(-u)
            elif f < L:
                Ssmall += Q(multiplicity, norm)
            else:
                Shigh += Q(multiplicity, norm)
        small_bound = Q(L-2)+Q(2, p)
        high_bound = (arb(m-1)/(L-1)).log()/2+arb(m)/(2*(L-1))+arb(3)/m
        assert Ssmall <= small_bound
        assert arb(Shigh.numerator)/Shigh.denominator < high_bound
        assert Ssplit < 10+4*arb(m).log()
        assert logarithm < explicit_R(p)
        records.append({"p": p, "m": m, "L": L, "u": str(Q(m+1, m)),
                        "R_interval": str(explicit_R(p)),
                        "complete_Euler_prefix_norm": 10000,
                        "prefix_prime_ideals": prefix_prime_ideals,
                        "prefix_log_interval": str(logarithm),
                        "small_f_first_power_sum": str(Ssmall),
                        "large_f_first_power_sum": str(Shigh),
                        "all_prefix_bounds_passed": True,
                        "full_zeta_value_computed": False})
    # Direct integral-comparison controls; finite rational checks are independent
    # of knowing which primes can occupy the corresponding residue class.
    comparisons = 0
    for f in range(2, 21):
        for a in (2, 3, 5, 11, 37):
            finite_sum = sum((Q(1, r**f) for r in range(a, a+100)), Q(0))
            assert finite_sum <= Q(1, a**f)+Q(1, (f-1)*a**(f-1))
            comparisons += 1
    return {"Arb_precision_bits": ctx.prec, "cyclotomic_prefixes": records,
            "rational_integral_comparisons": comparisons}


def enumerate_actual_ideals():
    p, n, X = 37, 36, 100000
    ds = [int(f) for f in divisors(n)]
    orders = {a: next(f for f in ds if pow(a, f, p) == 1) for a in range(1, p)}
    prime_ideals = []
    for ell in primerange(2, X+1):
        ell = int(ell)
        if ell == p:
            continue
        f = orders[ell % p]
        if f > X.bit_length():
            continue
        norm = ell**f
        if norm > X:
            continue
        assert f in (1, 2)
        for label in range(n//f):
            prime_ideals.append((norm, ell, label, f))
    prime_ideals.sort()
    assert len(prime_ideals) == 9522
    lookup = {(row[1], row[2]): i for i, row in enumerate(prime_ideals)}
    conjugate = {i: lookup[row[1], (row[2]+18) % 36 if row[3] == 1 else row[2]]
                 for i, row in enumerate(prime_ideals)}
    assert all(conjugate[conjugate[i]] == i for i in conjugate)
    assert min(row[0] for row in prime_ideals) == 149 and 149**3 > X
    ideals = {(): 1}
    for i, row in enumerate(prime_ideals):
        ideals[i,] = row[0]
    for i, left in enumerate(prime_ideals):
        if left[0]**2 > X:
            break
        for k in range(i, len(prime_ideals)):
            norm = left[0]*prime_ideals[k][0]
            if norm > X:
                break
            ideals[i, k] = norm
    assert len(ideals) == 13447
    return p, X, prime_ideals, conjugate, ideals


def mu(key):
    return (-1)**len(key) if len(set(key)) == len(key) else 0


def divisor_function(key, r):
    if r == 0:
        return int(not key)
    return prod(comb(e+r-1, e) for e in Counter(key).values())


def relative_coefficients(key, conjugate):
    powers = Counter(key)
    visited = set()
    mF = 1
    primitive = True
    fixed = True
    blocks = []
    for i in key:
        if i in visited:
            continue
        partner = conjugate[i]
        visited.update((i, partner))
        e, f = powers[i], powers[partner]
        if i == partner:
            mF = 0
            primitive = False
            blocks.append((i, partner, e))
        else:
            fixed &= e == f
            primitive &= min(e, f) == 0
            value = 2 if e == f else -1 if abs(e-f) == 1 else 0
            mF *= value
            blocks.append((i, partner, min(e, f)))
    return mF, int(primitive), fixed, blocks


def extended_divisors(key, conjugate):
    _, _, _, blocks = relative_coefficients(key, conjugate)
    for exponents in product(*(range(maximum+1) for _, _, maximum in blocks)):
        ext_key = []
        muF = 1
        for (i, partner, _), exponent in zip(blocks, exponents):
            if exponent > 1:
                muF = 0
            elif exponent == 1:
                muF *= -1
            ext_key.extend([i]*exponent)
            if partner != i:
                ext_key.extend([partner]*exponent)
        remaining = Counter(key)-Counter(ext_key)
        yield tuple(sorted(ext_key)), tuple(sorted(remaining.elements())), muF


def profile_value(norm, length):
    t = Q(norm)/length
    return t*(1-t) if 0 <= t <= 1 else Q(0)


def exact_ideal_identities():
    p, X, primes, conjugate, ideals = enumerate_actual_ideals()
    minimum_prime_norm = min(row[0] for row in primes)
    mF_values, primitive_values = {}, {}
    norm_histogram = Counter()
    modifications = Counter()
    inverse_counts = Counter()
    ordinary_counts = Counter()
    expanded_checks = 0
    for key, norm in ideals.items():
        mF, primitive, fixed, _ = relative_coefficients(key, conjugate)
        mF_values[key], primitive_values[key] = mF, primitive
        if not key:
            assert (mF, primitive) == (1, 1)
        for k in (3, 4, 5):
            assert norm < minimum_prime_norm**k
            expansion = sum((-1)**r*comb(k, r+1)*divisor_function(key, r)
                            for r in range(k))
            assert expansion == mu(key)
            expanded_checks += 1
        if fixed:
            Fnorm = isqrt(norm)
            assert Fnorm**2 == norm
            norm_histogram[Fnorm] += 1
        if mF != mu(key):
            modifications[norm] += mF-mu(key)
        inverse_counts[norm] += mF
        ordinary_counts[norm] += mu(key)
    assert dict(norm_histogram) == {1: 1, 73: 18, 149: 18, 223: 18}
    assert dict(modifications) == {5329: 18, 22201: 18, 49729: 18}
    convolution_checks = 0
    for key in ideals:
        direct_mF = direct_mu = direct_plain = direct_primitive = 0
        for ext_key, remaining, muF in extended_divisors(key, conjugate):
            assert ext_key in ideals and remaining in ideals
            direct_mF += mu(remaining)
            direct_mu += muF*mF_values[remaining]
            direct_plain += primitive_values[remaining]
            direct_primitive += muF
        assert direct_mF == mF_values[key]
        assert direct_mu == mu(key)
        assert direct_plain == 1
        assert direct_primitive == primitive_values[key]
        convolution_checks += 4
    harmonic_weight = sum((Q(count, norm) for norm, count in norm_histogram.items()), Q(0))
    assert harmonic_weight == 1+Q(18, 73)+Q(18, 149)+Q(18, 223)
    assert 1 < harmonic_weight < Q(3, 2)
    # A complete coefficient identity proves the transform for every character,
    # profile and norm twist. Independently check actual quadratic profiles with
    # rational lengths, retaining the scaled whole-profile argument.
    profile_records = []

    def raw_sum(C, length):
        return sum((count*profile_value(norm, length)
                    for norm, count in C.items()), Q(0))

    for length in (1000, 5328, 5329, 60000, 100000):
        forward = sum((count*raw_sum(ordinary_counts, Q(length, Fnorm*Fnorm))
                       for Fnorm, count in norm_histogram.items()), Q(0))
        inverse = raw_sum(inverse_counts, Q(length))
        assert forward == inverse
        reverse = raw_sum(inverse_counts, Q(length))
        for Fnorm, count in norm_histogram.items():
            if Fnorm > 1:
                reverse -= count*raw_sum(inverse_counts, Q(length, Fnorm*Fnorm))
        assert reverse == raw_sum(ordinary_counts, Q(length))
        profile_records.append({"X": length, "both_scaled_profile_transforms_exact": True,
                                "nonunit_norm_terms_retained":
                                    [q*q for q in norm_histogram if q > 1 and q*q <= length]})
    return {"p": p, "norm_bound": X, "prime_ideals": len(primes),
            "all_integral_ideals": len(ideals),
            "ordinary_inverse_expansions_checked": expanded_checks,
            "actual_valid_k": [3, 4, 5], "generic_norm_gap_valid_k": 4,
            "four_convolutions_pointwise_checks": convolution_checks,
            "extended_F_ideal_norm_multiplicities": dict(norm_histogram),
            "complete_inverse_modification_norm_counts": dict(modifications),
            "exact_critical_transfer_weight": str(harmonic_weight),
            "critical_transfer_weight_below_three_halves": True,
            "rational_profile_checks": profile_records,
            "actual_extension_Hecke_characters_or_zeros_constructed": False,
            "ideal_prime_labels": "Actual cyclotomic splitting; no new character values assigned."}


def main():
    report = {
        "uniform_zeta_preprocessing_prefix_controls": interval_prefix_checks(),
        "actual_ideal_inverse_and_transfer": exact_ideal_identities(),
        "external_partial_theorem": {
            "name": "Brun-Titchmarsh upper bound",
            "original_DOI": "https://doi.org/10.1112/S0025579300004708",
            "author_paper_formula_checked":
                "https://www.ford126.web.illinois.edu/wwwpapers/sigphi.pdf",
            "scope_checked": "Introduction, first page; same interval bound.",
            "whole_original_large_sieve_proof_reproved": False},
        "uniform_oscillatory_unit_twist_moment_proved": False,
        "fixed_polynomial_length_zero_detector_proved": False,
        "weighted_Hecke_zero_density_proved": False,
        "all_exponent_finite_window_detection_proved": False,
        "new_unconditional_exponents_proved": [],
        "full_FLT_proved": False,
    }
    sources = ["FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
               "verify_critical_moment_transfer.py",
               "PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md",
               "verify_primitive_ideal_unit_sieve.py",
               "POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md",
               "KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md",
               "AUXILIARY_CHARACTER_COVERAGE.md"]
    report["source_sha256"] = {file: sha256((ROOT/file).read_bytes()).hexdigest()
                              for file in sources}
    (ROOT/"critical_moment_transfer_checks.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    actual = report["actual_ideal_inverse_and_transfer"]
    print(json.dumps({"all_ideals": actual["all_integral_ideals"],
                      "inverse_expansions": actual["ordinary_inverse_expansions_checked"],
                      "four_convolution_checks": actual["four_convolutions_pointwise_checks"],
                      "critical_transfer_weight": actual["exact_critical_transfer_weight"],
                      "weighted_Hecke_zero_density_proved": False, "full_FLT_proved": False}))


if __name__ == "__main__":
    main()
