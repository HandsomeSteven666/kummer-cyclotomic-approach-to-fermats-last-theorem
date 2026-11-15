"""Mellin-unitary kernels and finite actual Riesz counting energies.

All Hecke arithmetic below is finite ideal data, not continued L-values.
Kernel and tail estimates are proved in the companion manuscript.
"""

from fractions import Fraction as Q
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
import json

import numpy as np
from flint import acb, arb, ctx
from sympy import Matrix, Rational, integer_nthroot

from verify_critical_moment_transfer import explicit_R
from verify_projected_ideal_counts import (
    actual_A_ideal_counts, independent_cyclotomic_profile)


ROOT = Path(__file__).resolve().parent


def ball(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def beta_rational(s, k):
    value = acb(factorial(k))
    for j in range(k+1):
        value /= s+j
    return value


def critical_gram(k, m, n):
    B, A = max(m, n), min(m, n)
    r = Q(A, B)
    return sum((Q(comb(k, j))*(1-r)**(k-j)*r**j/Q(k+j+1)
                for j in range(k+1)), Q(0))/B


def kernel_unitarity_controls():
    ctx.prec = 192
    unit_checks = 0
    for p in (13, 37, 631):
        h, k = (p-1)//2, p
        logq = (2*p-3)*arb(p).log()
        for t in (Q(0), Q(1, 7), Q(1), Q(20)):
            s = acb(arb(1)/2, ball(t))
            gamma_phase = (acb(2*arb.pi())**(2*s-1)
                           *(1-s).gamma()/s.gamma())**h
            assert abs(gamma_phase).overlaps(arb(1))
            beta, beta_dual = beta_rational(s, k), beta_rational(1-s, k)
            A = ((acb(arb(1)/2)-s)*logq).exp()*gamma_phase*beta/beta_dual
            B = ((s-acb(arb(1)/2))*logq).exp()/gamma_phase*beta_dual/beta
            assert abs(A).overlaps(arb(1))
            assert (A*B).overlaps(acb(1))
            unit_checks += 1
    exact_pairs = 0
    norms = (1, 2, 5, 149)
    for k in (1, 2, 13, 37):
        matrix = []
        for m in norms:
            row = []
            for n in norms:
                positive = critical_gram(k, m, n)
                B = max(m, n)
                direct = sum((Q((-1)**(i+j)*comb(k, i)*comb(k, j)
                                *m**i*n**j, (i+j+1)*B**(i+j+1))
                              for i in range(k+1) for j in range(k+1)), Q(0))
                assert direct == positive > 0
                if m == n:
                    assert positive == Q(1, (2*k+1)*m)
                row.append(Rational(positive.numerator, positive.denominator))
                exact_pairs += 1
            matrix.append(row)
        M = Matrix(matrix)
        assert all(M[:j, :j].det() > 0 for j in range(1, len(norms)+1))
    # Independent rational-integral check of the full beta L2 norm.
    ctx.prec = 256
    integral_rows = []
    for k, T in ((3, 32), (13, 32), (37, 64)):
        def integrand(t, analytic):
            return beta_rational(acb(arb(1)/2)+acb(0, 1)*t, k)*beta_rational(
                acb(arb(1)/2)-acb(0, 1)*t, k)
        partial = acb.integral(integrand, -T, T, rel_tol=arb("1e-65"),
                               abs_tol=arb("1e-70")).real/(2*arb.pi())
        tail = arb(factorial(k))**2/(arb.pi()*(2*k+1)*arb(T)**(2*k+1))
        exact = arb(1)/(2*k+1)
        assert partial <= exact and exact <= partial+tail
        integral_rows.append({"k": k, "height_cutoff": T,
                              "partial_beta_norm_interval": str(partial),
                              "rigorous_omitted_tail_upper": str(tail),
                              "full_kernel_norm_exact": str(Q(1, 2*k+1))})
    return {"unitary_multiplier_controls": unit_checks,
            "independent_exact_critical_Gram_pairs": exact_pairs,
            "independent_beta_integral_controls": integral_rows,
            "kernel_norm_assumed_to_bound_infinite_arithmetic_sum": False}


def energy_cutoff_controls():
    ctx.prec = 192
    hrows = []
    rational_base_bound = Q(51701, 216000)
    tail_uniform_bound = Q(5, 17)+rational_base_bound
    assert tail_uniform_bound == Q(1958917, 3672000) < 1
    assert arb(13).log() > arb(5)/2
    assert arb(64).log() < arb(21)/5
    for p in (13, 37, 631):
        h = (p-1)//2
        C0 = (2*arb.pi())**(-arb(3)/2)*(arb(1)/4).gamma()/(arb(3)/4).gamma()
        C = 2*arb(factorial(p))*C0**h
        Znear = (2*explicit_R(p)).exp()/(1-arb(p)**(-arb(5)/4))
        Z = min(Znear, arb(5)**(p-1))
        J = 4*factorial(p)*5**(p-1)
        for support, exponent in (("target", p-2), ("A", 2*p-3), ("B", 2*p-7)):
            q = p**exponent
            root, exact = integer_nthroot(q**15*J**20, 17)
            H = max(64, int(root)+(not exact))
            assert H**17 >= q**15*J**20
            assert (H-1)**17 < q**15*J**20
            oldH = q*J*J
            assert H < oldH
            logH = arb(H).log()
            A2_log = 2*C.log()+2*Z.log()+arb(3)/2*arb(q).log()
            first = ((2*arb(10)/17).log()+A2_log-arb(17)/10*logH).exp()
            a, lp = arb(6)/5, arb(p).log()
            b = 1+logH/lp
            second = 2*(-a*logH).exp()*(
                b*b/a+2*b/(lp*a*a)+2/(lp*lp*a*a*a))
            assert first <= arb(5)/17 and second < ball(rational_base_bound)
            assert first+second < ball(tail_uniform_bound)
            hrows.append({"p": p, "support": support, "q_exponent": exponent,
                          "log_new_energy_cutoff_interval": str(logH),
                          "log_previous_maximum_cutoff_interval": str(arb(oldH).log()),
                          "energy_cutoff_binary_sha256": sha256(
                              H.to_bytes((H.bit_length()+7)//8, "big")).hexdigest(),
                          "explicit_energy_tail_upper_interval": str(first+second)})
    return {"uniform_tail_rational_upper": str(tail_uniform_bound),
            "integer_energy_cutoff_controls": hrows}


def actual_norm_gram(counts, bound=100000):
    p, n = 37, 36
    norms = sorted(m for m in counts if 1 < m <= bound)
    X = np.zeros((len(norms), p, p), dtype=np.int64)
    for i, m in enumerate(norms):
        for (a, b), c in counts[m].items():
            X[i, a, b] = c
    flat = X.reshape((len(norms), p*p))
    rows, cols, totals = X.sum(axis=2), X.sum(axis=1), X.sum(axis=(1, 2))
    assert 3*p*p*int(totals.sum())**2 < 2**63
    gram = p*p*(flat@flat.T)-p*(rows@rows.T+cols@cols.T)+np.outer(totals, totals)
    assert np.array_equal(gram, gram.T) and np.all(np.diag(gram) >= 0)
    means = [Q(p*p*int(X[i, 0, 0])-p*int(rows[i, 0]+cols[i, 0])
               +int(totals[i]), n*n) for i in range(len(norms))]
    checks = []
    for m, l in ((149, 223), (149, 22201), (5329, 21017), (33227, 49729)):
        C = counts[m]+counts[l]
        combined, _ = independent_cyclotomic_profile(C)
        cm, _ = independent_cyclotomic_profile(counts[m])
        cl, _ = independent_cyclotomic_profile(counts[l])
        cross = (combined-cm-cl)/2
        assert cross == Q(int(gram[norms.index(m), norms.index(l)]), n*n)
        checks.append({"norms": [m, l], "independent_cyclotomic_cross": str(cross)})
    return norms, gram, means, checks


def incomplete_beta_table(B, H, k, b):
    z = 1-arb(B)/H
    one_minus = arb(B)/H
    # B_z(1,b), then exact contiguous recurrence in its first parameter.
    base = (1-one_minus**b)/b
    values = {1: base}
    power, remaining = z, one_minus**b
    for a in range(1, 2*k+1):
        base = (a*base-power*remaining)/(a+b)
        values[a+1] = base
        power *= z
    # Independent library evaluation at both ends and the middle.
    for a in (k+1, k+k//2+1, 2*k+1):
        assert values[a].overlaps(z.beta_lower(a, b))
    return [values[k+j+1] for j in range(k+1)]


def finite_actual_energy(norms, gram, means, k, H=100000):
    # High precision is needed for the incomplete-beta recurrence near z=0.
    ctx.prec = 1280
    sigma2 = arb(6)/5
    beta_tables = {B: incomplete_beta_table(B, H, k, sigma2) for B in norms}
    Bfactors = {B: arb(B)**(-sigma2) for B in norms}
    powers = {A: [A**j for j in range(k+1)] for A in norms}
    choose = [comb(k, j) for j in range(k+1)]
    full, common, diagonal = arb(0), arb(0), arb(0)
    used_pairs = 0
    for ib, B in enumerate(norms):
        table, factor, denominator = beta_tables[B], Bfactors[B], powers[B][k]
        for ia in range(ib+1):
            A = norms[ia]
            if A == B:
                integral = factor*table[k]
            else:
                diff_powers = [(B-A)**j for j in range(k+1)]
                weighted = sum((choose[j]*diff_powers[k-j]*powers[A][j]*table[j]
                                for j in range(k+1)), arb(0))
                integral = factor*weighted/denominator
            multiplicity = 1 if ia == ib else 2
            contribution = integral*int(gram[ia, ib])/(36*36)
            full += multiplicity*contribution
            common += multiplicity*ball(means[ia]*means[ib])*integral
            if ia == ib:
                diagonal += contribution
            used_pairs += 1
    assert full > 0 and common > 0 and full-common > 0
    # Use shorter displayed intervals, while preserving the rigorous radius.
    ctx.prec = 192
    def compact(x):
        return str(x+arb(0))
    return {"p": 37, "sigma": "3/5", "smoothing_order": k,
            "finite_Y_interval": [38, H],
            "exact_ideal_norm_pairs": used_pairs,
            "full_finite_Riesz_energy_interval": compact(full),
            "common_mean_energy_interval": compact(common),
            "centered_variance_energy_interval": compact(full-common),
            "norm_diagonal_energy_interval": compact(diagonal),
            "offdiagonal_energy_interval": compact(full-diagonal),
            "actual_infinite_energy_upper_bound_inferred": False}


def independent_incomplete_kernel_controls():
    ctx.prec = 256
    results = []
    for k, m, n, H in ((1, 149, 223, 1000), (2, 149, 149, 5329),
                        (3, 223, 5329, 100000)):
        B, A = max(m, n), min(m, n)
        b = arb(6)/5
        z, r = 1-arb(B)/H, Q(A, B)
        positive = arb(B)**(-b)*sum(
            (comb(k, j)*ball((1-r)**(k-j)*r**j)*z.beta_lower(k+j+1, b)
             for j in range(k+1)), arb(0))
        direct = arb(0)
        for i in range(k+1):
            for j in range(k+1):
                exponent = b+i+j
                direct += ((-1)**(i+j)*comb(k, i)*comb(k, j)*m**i*n**j
                           *(arb(B)**(-exponent)-arb(H)**(-exponent))/exponent)
        assert positive.overlaps(direct) and positive > 0
        results.append({"k": k, "norms": [m, n], "H": H,
                        "independent_positive_and_alternating_forms_overlap": True})
    return results


def main():
    unitarity = kernel_unitarity_controls()
    cutoff = energy_cutoff_controls()
    controls = independent_incomplete_kernel_controls()
    counts, arithmetic = actual_A_ideal_counts()
    norms, gram, means, cross = actual_norm_gram(counts)
    energies = [finite_actual_energy(norms, gram, means, k) for k in (1, 2, 37)]
    report = {
        "unitary_Mellin_kernel_controls": unitarity,
        "finite_energy_cutoff_and_explicit_tail_controls": cutoff,
        "independent_incomplete_energy_kernel_controls": controls,
        "fresh_actual_ideal_enumeration": arithmetic,
        "independent_actual_norm_Gram_controls": cross,
        "actual_finite_Riesz_energies": energies,
        "proved_in_companion_manuscript": {
            "critical_kernel_norm_exactly_one_over_two_k_plus_one": True,
            "kernel_normalized_sup_bound_has_no_factorial_or_degree_loss": True,
            "full_transform_is_unitary_involution": True,
            "actual_L_weighted_energy_Plancherel_identity": True,
            "geometric_count_energy_controls_original_positive_log_mass": True,
            "explicit_finite_energy_range_has_uniform_tail_below_one": True},
        "actual_full_H_energy_integral_computed": False,
        "required_small_p_dependence_of_actual_finite_energy_proved": False,
        "uniform_target_plus_dense_positive_log_mass_bound_proved": False,
        "actual_detection_Hecke_values_or_zeros_computed": False,
        "new_continuous_exponent_range": False,
        "full_FLT_proved": False}
    sources = ["MELLIN_UNITARITY_AND_FINITE_RIESZ_ENERGY.md",
               "verify_mellin_riesz_energy.py",
               "RIESZ_COUNTS_AND_SHARP_DUAL_OBSTRUCTIONS.md",
               "riesz_counts_checks.json",
               "PROJECTED_IDEAL_COUNTS_AND_POSITIVE_SMOOTHING.md",
               "projected_ideal_counts_checks.json", "verify_projected_ideal_counts.py",
               "REAL_KUMMER_ROOT_NUMBERS_AND_ANALYTIC_CENTERING.md",
               "STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
               "FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md",
               "verify_critical_moment_transfer.py",
               "UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md"]
    report["source_sha256"] = {
        name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}
    (ROOT/"mellin_riesz_energy_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"exact_critical_Gram_pairs":
                      unitarity["independent_exact_critical_Gram_pairs"],
                      "actual_ideal_norms": len(norms),
                      "finite_energy_orders": [e["smoothing_order"] for e in energies],
                      "finite_energy_intervals": [e["full_finite_Riesz_energy_interval"]
                                                  for e in energies],
                      "full_FLT_proved": False}))


if __name__ == "__main__":
    main()
