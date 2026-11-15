"""Uniform Riesz correlations and signed local Artin-count energy bounds.

Actual finite integrals, complete energies of finite polynomials, and unknown
complete arithmetic energies are deliberately distinguished.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import comb
from pathlib import Path
import json

import numpy as np
from flint import arb, acb, ctx

from verify_primitive_riesz_energy import actual_conjugate_factorizations
from verify_mellin_riesz_energy import actual_norm_gram, finite_actual_energy

ROOT = Path(__file__).resolve().parent


def ar(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def beta(a, b):
    return a.gamma()*arb(b).gamma()/(a+b).gamma()


def kernel(m, l, k, sigma):
    M, a = max(m, l), min(m, l)
    r, u = arb(a)/M, 2*sigma
    return arb(M)**(-u)*sum(
        (comb(k, j)*(1-r)**(k-j)*r**j*beta(arb(k+j+1), u)
         for j in range(k+1)), arb(0))


def kernel_controls():
    ctx.prec = 256
    rows = []
    for sigma_q in (Q(1, 4), Q(3, 5), Q(1)):
        sigma = ar(sigma_q)
        u = 2*sigma
        for k in (1, 2, 13, 37, 101):
            Bk = beta(u, 2*k+1)
            for m, l in ((1, 1), (1, 2), (2, 17), (1, 10000)):
                I = kernel(m, l, k, sigma)
                norm = I*(arb(m)*l)**sigma/Bk
                ratio = (arb(min(m, l))/max(m, l))**sigma
                assert not norm < ratio
                assert not norm > 1
                assert norm < 2**u*ratio or m == l
                scaled = (arb(k)*(m+l))**u*I
                error = u.gamma()-scaled
                assert error > 0
                assert error < u.gamma()*u*(u+3)/k
                rows.append({"sigma": str(sigma_q), "k": k, "norms": [m, l],
                             "normalized_correlation": str(norm),
                             "uniform_gamma_limit_error": str(error)})
    # Independently integrate three kernels directly, without the beta expansion.
    quadratures = []
    for m, l, k in ((1, 2, 1), (2, 17, 13), (1, 2, 37)):
        sigma, M = arb(3)/5, max(m, l)
        def f(z, analytic):
            # The substitution x=z^5 removes the fractional-power endpoint:
            # x^(6/5-1) dx = 5*z^5 dz. The integrand is a polynomial.
            return 5*z**5*(1-arb(m)/M*z**5)**k*(1-arb(l)/M*z**5)**k
        direct = acb.integral(f, 0, 1, rel_tol=1e-55, abs_tol=1e-60).real*arb(M)**(-2*sigma)
        exact = kernel(m, l, k, sigma)
        assert direct.is_finite() and exact.is_finite() and direct.overlaps(exact)
        quadratures.append({"norms": [m, l], "k": k,
                            "independent_direct_integral": str(direct)})
    return {"positive_beta_kernel_controls": rows, "independent_quadratures": quadratures}


def derivative_and_inverse_controls():
    ctx.prec = 256
    sigma, R = arb(3)/5, arb(64)
    derivative, inverse = [], []
    for k in (1, 2, 13, 37):
        Bk = beta(2*sigma, 2*k+1)
        exact = Bk*sigma*(k+sigma)/(2*k-1)
        def f(t, analytic):
            z = (-t).exp()
            d = -sigma*(-sigma*t).exp()*(1-z)**k
            d += k*(-(sigma+1)*t).exp()*(1-z)**(k-1)
            return d*d
        prefix = acb.integral(f, 0, R, rel_tol=1e-55, abs_tol=1e-60).real
        assert prefix.is_finite()
        tail = sigma*(-2*sigma*R).exp()+arb(k*k)/(sigma+1)*(-2*(sigma+1)*R).exp()
        assert prefix.lower() < exact.upper()
        assert exact.lower() < (prefix+tail).upper()
        derivative.append({"k": k, "exact_complete_derivative_energy": str(exact),
                           "independent_integral_prefix": str(prefix),
                           "rigorous_tail_upper": str(tail)})
    for k in (1, 13, 37, 631):
        Bk = beta(2*sigma, 2*k+1)
        for t in (0, 1, 10, 100):
            s, M = acb(sigma, t), acb(sigma, t)
            for j in range(1, k+1):
                M *= 1+s/j
            lhs = Bk*(M*M.conjugate()).real
            rhs = (2*sigma).exp()*(2*sigma).gamma()*(sigma*sigma+t*t)*(arb.pi()*t).exp()
            assert lhs < rhs
            inverse.append({"k": k, "t": t,
                            "normalized_inverse_beta_squared": str(lhs),
                            "k_independent_upper": str(rhs)})
    return {"weak_derivative_normalization": derivative,
            "smoothing_independent_inverse_controls": inverse}


def local_profile(norms, gram, means, subdivisions):
    """Piecewise-constant local signed counts, evaluated from exact Gram entries."""
    ctx.prec = 256
    sigma, eta = arb(3)/5, arb(2).log()/subdivisions
    n2 = 36*36
    groups = defaultdict(list)
    for i, m in enumerate(norms):
        if m & (m-1) == 0:
            j = (m.bit_length()-1)*subdivisions
        else:
            j = (arb(m).log()/eta).floor().unique_fmpz()
            assert j is not None
            j = int(j)
        groups[j].append(i)
    weights = [arb(m)**(-sigma) for m in norms]
    A, B, Ac, Bc = (arb(0) for _ in range(4))
    records = []
    for block, ids in sorted(groups.items()):
        current, mean, integral, common_integral = (arb(0) for _ in range(4))
        used = []
        for pos, i in enumerate(ids):
            wi = weights[i]
            current += wi*wi*int(gram[i, i])/n2
            current += 2*wi*sum((weights[j]*int(gram[i, j])/n2 for j in used), arb(0))
            mean += wi*ar(means[i])
            assert current > 0 and not current < mean*mean
            left = arb(norms[i]).log()-block*eta
            right = arb(norms[ids[pos+1]]).log()-block*eta if pos+1 < len(ids) else eta
            gap = right-left
            assert gap >= 0
            integral += gap*current
            common_integral += gap*mean*mean
            used.append(i)
        A += current
        B += integral
        Ac += mean*mean
        Bc += common_integral
        records.append({"log_block_index": block, "norms_in_block": len(ids),
                        "endpoint_full_squared_norm": str(current),
                        "local_partial_count_integral": str(integral),
                        "endpoint_common_mean_squared": str(mean*mean)})
    k, length = 37, 100
    Bk = beta(2*sigma, 2*k+1)
    # Positive Gram row sum: finite prefix plus a rigorous geometric tail.
    row_sum = arb(1)
    for d in range(1, length+1):
        M = (d*eta).exp()
        row_sum += 2*kernel(arb(1), M, k, sigma)*M**sigma/Bk
    tail = 2**(2*sigma+1)*(-sigma*eta*(length+1)).exp()/(1-(-sigma*eta).exp())
    row_sum += tail
    gmax = (sigma*sigma.log()+k*arb(k).log()-(k+sigma)*(k+sigma).log()).exp()
    variation = 2*gmax/Bk.sqrt()
    assert variation*variation < 4*arb(1).exp()*(2*sigma)*(3*sigma)**(2*sigma)
    bound = ((row_sum*A).sqrt()+variation*B.sqrt())**2
    assert A > 0 and B > 0 and A-Ac > 0 and B-Bc > 0
    return {"dyadic_subdivisions": subdivisions, "eta": str(eta),
            "local_endpoint_energy_A": str(A),
            "local_partial_count_energy_B": str(B),
            "endpoint_common_mean_energy": str(Ac),
            "partial_count_common_mean_energy": str(Bc),
            "endpoint_centered_variance_energy": str(A-Ac),
            "partial_count_centered_variance_energy": str(B-Bc),
            "positive_shift_Gram_complete_row_sum_upper": str(row_sum),
            "row_sum_omitted_tail_upper": str(tail),
            "normalized_derivative_total_variation": str(variation),
            "normalized_finite_polynomial_energy_upper": str(bound),
            "blocks": records}


def finite_polynomial_complete_energy(norms, gram, means, k):
    ctx.prec = 384
    u = arb(6)/5
    betas = [beta(arb(k+j+1), u) for j in range(k+1)]
    powers = {m: [m**j for j in range(k+1)] for m in norms}
    choose = [comb(k, j) for j in range(k+1)]
    full, common, diagonal = arb(0), arb(0), arb(0)
    for ib, M in enumerate(norms):
        factor = arb(M)**(-u)
        for ia in range(ib+1):
            m = norms[ia]
            if m == M:
                I = factor*betas[k]
            else:
                dp = [(M-m)**j for j in range(k+1)]
                I = factor*sum(
                    (choose[j]*dp[k-j]*powers[m][j]*betas[j]
                     for j in range(k+1)), arb(0))/powers[M][k]
            multiplicity = 1 if ia == ib else 2
            full += multiplicity*I*int(gram[ia, ib])/(36*36)
            common += multiplicity*I*ar(means[ia]*means[ib])
            if ia == ib:
                diagonal += I*int(gram[ia, ib])/(36*36)
    assert full > common > 0
    return full, common, diagonal


def actual_primitive_blocks():
    full, primitive, metadata = actual_conjugate_factorizations()
    padded = {m: Counter(primitive.get(m, {})) for m in full}
    norms, gram, means, checks = actual_norm_gram(padded)
    active = [i for i, m in enumerate(norms) if sum(padded[m].values())]
    norms = [norms[i] for i in active]
    gram = gram[np.ix_(active, active)]
    means = [means[i] for i in active]
    profiles = [local_profile(norms, gram, means, r) for r in (1, 2, 4, 8)]
    k = 37
    full_poly, common_poly, diagonal_poly = finite_polynomial_complete_energy(norms, gram, means, k)
    Bk = beta(arb(6)/5, 2*k+1)
    normalized = full_poly/Bk
    absolute_triangle = sum(
        (arb(int(gram[i, i])).sqrt()/36*arb(m)**(-arb(3)/5)
         for i, m in enumerate(norms)), arb(0))**2
    for row in profiles:
        assert normalized < arb(row["normalized_finite_polynomial_energy_upper"])
    finite = finite_actual_energy(norms, gram, means, k)
    ctx.prec = 256
    assert arb(finite["full_finite_Riesz_energy_interval"]) < full_poly
    assert normalized < absolute_triangle
    return {"fresh_ideal_factorization": metadata,
            "primitive_nonbaseline_norm_blocks": len(norms),
            "independent_cyclotomic_Gram_checks": checks,
            "finite_actual_Y_energy": finite,
            "complete_finite_polynomial_energy": str(full_poly+arb(0)),
            "complete_finite_polynomial_common_mean_energy": str(common_poly+arb(0)),
            "complete_finite_polynomial_norm_diagonal": str(diagonal_poly+arb(0)),
            "complete_finite_polynomial_distinct_norm_term": str(full_poly-diagonal_poly+arb(0)),
            "normalized_complete_finite_polynomial_energy": str(normalized+arb(0)),
            "normalized_global_absolute_triangle_upper": str(absolute_triangle+arb(0)),
            "signed_local_profiles": profiles,
            "finite_polynomial_full_energy_is_full_actual_Hecke_energy": False,
            "actual_full_energy_or_log_mass_small_inferred": False}


def main():
    kernels = kernel_controls()
    analytic = derivative_and_inverse_controls()
    actual = actual_primitive_blocks()
    sources = [
        "RIESZ_CORRELATION_KERNEL_AND_LOCAL_ARTIN_COUNTS.md",
        "verify_local_artin_energy.py",
        "EULER_SIEVE_MULTIPLIERS_AND_EFFECTIVE_ENERGY.md",
        "euler_sieve_effective_energy_checks.json",
        "MELLIN_UNITARITY_AND_FINITE_RIESZ_ENERGY.md",
        "verify_mellin_riesz_energy.py",
        "verify_projected_ideal_counts.py",
        "verify_primitive_riesz_energy.py",
        "primitive_riesz_energy_checks.json",
        "DENSE_UNIT_TRACE_GRAM_AND_COMMON_FROBENIUS.md",
        "STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md",
    ]
    report = {
        "normalized_correlation_kernel_controls": kernels,
        "independent_derivative_and_inverse_controls": analytic,
        "actual_primitive_A_family_local_counts": actual,
        "source_review": {
            "url": "https://arxiv.org/abs/2609.03855v2",
            "author": "Karl-Mikael Perfekt",
            "title": "A Fejer-Riesz inequality for Dirichlet series",
            "version": "v2, September 2026",
            "full_primary_text_read_and_page3_rendered": True,
            "pdf_sha256": "bfe0a363e9e0cf6218d27e46396015000439abd111858b2e59ce79faa4805012",
            "horizontal_embedding_misapplied_to_vertical_boundary": False,
        },
        "proved_in_companion_manuscript": {
            "normalized_log_norm_correlation_width_independent_of_k": True,
            "uniform_Hankel_kernel_limit": True,
            "signed_local_cumulative_count_energy_bound": True,
            "constants_independent_of_degree_conductor_and_number_of_blocks": True,
            "normalized_energy_to_log_mass_interface_independent_of_k": True,
            "effective_finite_local_count_sufficient_condition": True,
        },
        "new_continuous_exponent_range": False,
        "required_uniform_signed_local_count_estimate_proved": False,
        "actual_continued_Hecke_values_or_zeros_computed": False,
        "full_FLT_proved": False,
        "source_sha256": {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in sources},
    }
    (ROOT/"local_artin_energy_checks.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({
        "normalized_kernel_controls": len(kernels["positive_beta_kernel_controls"]),
        "actual_primitive_norm_blocks": actual["primitive_nonbaseline_norm_blocks"],
        "complete_finite_polynomial_energy": actual["complete_finite_polynomial_energy"],
        "full_FLT_proved": False,
    }))


if __name__ == "__main__":
    main()
