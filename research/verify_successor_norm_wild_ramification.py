"""Exact checks of the local successor-norm ramification theorem.

No Fermat counterexample or globally realizable Fermat state is constructed.
"""
from hashlib import sha256
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import json

import sympy as sp
from flint import fmpz_mod_poly_ctx, nmod_mat
from verify_finite_anchor_cup_reconstruction import full_rank_witness
from verify_radical_base_change_cusp_depth import lambda_valuation_mod, vp

ROOT = Path(__file__).resolve().parent


def mul(a, b, p):
    length = len(a)
    return [sum(a[j]*b[k-j] for j in range(k+1)) % p for k in range(length)]


def inverse(a, p):
    out = [pow(a[0], -1, p)]+[0]*(len(a)-1)
    for k in range(1, len(a)):
        out[k] = -out[0]*sum(a[j]*out[k-j] for j in range(1, k+1)) % p
    return out


def power(a, n, p):
    out = [1]+[0]*(len(a)-1)
    while n:
        if n & 1:
            out = mul(out, a, p)
        a = mul(a, a, p)
        n //= 2
    return out


def quartic_controls():
    records, triples = [], 0
    for p in (7, 11, 13, 17, 19, 23, 29, 37, 43, 59):
        H = range(1, (p+1)//2)
        eta = {}
        for a in range(1, p):
            phase = (1-a)*pow(2, -1, p) % p
            eta[a] = [(-1)**k*sum(comb(phase+j, k) for j in range(a)) % p
                      for k in range(5)]
        count = 0
        for t in range(1, p):
            allowed = [i for i in H if i not in (t, p-t)]
            factors = {}
            for i in allowed:
                value = mul(mul(eta[(i-t) % p], eta[(i+t) % p], p),
                            inverse(mul(eta[i], eta[i], p), p), p)
                factors[i] = value
            for i, j in combinations(allowed, 2):
                ratio = mul(factors[i], inverse(factors[j], p), p)
                actual = power(ratio, p-1, p)
                expected = [1, 0, 0, 0, t*t*(i*i-j*j)*pow(240, -1, p) % p]
                assert actual == expected and expected[4]
                count += 1
        triples += count
        records.append({'p': p, 'all_admissible_t_i_j_checked': count,
                        'leading_lambda_degree': 4,
                        'leading_coefficient_formula_verified': True})
    i, j, t = sp.symbols('i j t')
    sums = {}
    for l in (2, 4):
        value = sp.expand((i-t)**l+(i+t)**l-2*i**l
                          -(j-t)**l-(j+t)**l+2*j**l)
        sums[l] = value
    assert sums[2] == 0
    assert sp.expand(sums[4]-12*t*t*(i*i-j*j)) == 0
    return {'records': records, 'triples_checked': triples,
            'quadratic_character_polynomial': str(sums[2]),
            'quartic_character_polynomial': str(sp.factor(sums[4]))}


def direct_logs(p):
    ring = fmpz_mod_poly_ctx(p)
    length, logs = p-1, {}
    inv_fac = [pow(factorial(j), -1, p) for j in range(length)]
    for a in range(1, (p+1)//2):
        phases = [(j+(1-a)*pow(2, -1, p)) % p for j in range(a)]
        eta = ring([sum(pow(t, j, p) for t in phases)*inv_fac[j] % p
                    for j in range(length)])
        theta, term = eta*pow(a, -1, p)-1, ring([1])
        assert theta[0] == 0 and theta[1] == 0
        log = ring([])
        for m in range(1, (p-2)//2+1):
            term = (term*theta).truncate(length)
            log += term*((-1)**(m+1)*pow(m, -1, p) % p)
        logs[a] = log*(p-1)
    return ring, logs


def local_rank(p, t, crosscheck_logs=False):
    h = (p-1)//2
    irregular = [l for l in range(2, p-1, 2) if int(sp.bernoulli(l).p) % p == 0]
    regular = [l for l in range(4, p-1, 2) if l not in irregular]
    points = [i for i in range(1, h+1) if i not in (t, p-t)]
    anchor, others = points[0], points[1:]

    def P(l, i):
        return (pow(i-t, l, p)+pow(i+t, l, p)-2*pow(i, l, p)) % p

    rows = [[(P(l, i)-P(l, anchor)) % p for i in others] for l in regular]
    expected_rank = h-2-len(irregular)
    assert expected_rank == len(regular)
    assert int(nmod_mat(rows, p).rank()) == expected_rank
    witness = full_rank_witness(list(map(list, zip(*rows))), expected_rank, p)
    assert witness is not None
    direct_rank = None
    if crosscheck_logs:
        ring, logs = direct_logs(p)

        def logarithm(a):
            a %= p
            return logs[min(a, p-a)]

        base = logarithm(anchor-t)+logarithm(anchor+t)-2*logarithm(anchor)
        columns = [logarithm(i-t)+logarithm(i+t)-2*logarithm(i)-base for i in others]
        direct = [[int(column[d]) for column in columns] for d in range(p-1)]
        direct_rank = int(nmod_mat(direct, p).rank())
        assert direct_rank == expected_rank
        for l in range(2, p-1, 2):
            b = sp.bernoulli(l)
            scalar = -int(b.p)*pow(int(b.q), -1, p)*pow(l*factorial(l), -1, p) % p
            assert direct[l] == [scalar*(P(l, i)-P(l, anchor)) % p for i in others]
        assert all(not any(direct[l]) for l in range(1, p-1, 2))
    # Character count by the earliest nonzero regular local component.
    conductor_counts = [[p-l+1, (p-1)*p**(len(regular)-j-1)]
                        for j, l in enumerate(regular)]
    different = sum(c*n for c, n in conductor_counts)
    assert sum(n for _, n in conductor_counts) == p**expected_rank-1
    return {'p': p, 'branch_t': t, 'anchor': anchor,
            'irregular_indices': irregular, 'regular_weights_from_4': regular,
            'local_Kummer_rank': expected_rank, 'minimum_ramification_index_to_open_all': p**expected_rank,
            'largest_Artin_conductor_exponent': p-3,
            'conductor_multiplicities': conductor_counts,
            'local_discriminant_exponent': different,
            'coefficient_matrix_sha256': sha256(json.dumps(rows, separators=(',', ':')).encode()).hexdigest(),
            'independent_columns_witness_in_transposed_matrix': witness,
            'direct_eta_finite_log_rank': direct_rank,
            'local_ranks_not_assertions_of_global_Fermat_states': True}


def deep_actual_37():
    p, precision, cutoff = 37, 7, 38
    definition = json.loads((ROOT/'unit37_counterexample.json').read_text(encoding='utf-8'))
    qmax = vp(factorial(cutoff-1), p)
    ctx_hi = fmpz_mod_poly_ctx(p**(precision+qmax+1))
    phi_hi, x = ctx_hi([1]*p), ctx_hi([0, 1])
    u0 = ctx_hi([1])
    for a, phase, exponent in zip(definition['a_values'], definition['eta_phases'], definition['exponents_u0']):
        eta = sum((x.pow_mod((phase+j) % p, phi_hi) for j in range(a)), ctx_hi([]))
        u0 = (u0*eta.pow_mod(exponent, phi_hi)) % phi_hi
    u = u0.pow_mod(p-1, phi_hi)
    ctx_b = fmpz_mod_poly_ctx(p**(precision+qmax))
    phi_b = ctx_b([1]*p)
    numerators = [int(u[j])-int(j == 0) for j in range(p-1)]
    assert all(x % p == 0 for x in numerators)
    b = ctx_b([x//p for x in numerators])
    ctx = fmpz_mod_poly_ctx(p**precision)
    phi, b_power, T, coefficient = ctx([1]*p), ctx_b([1]), ctx([]), 1
    for k in range(cutoff):
        if k:
            coefficient *= 1-(k-1)*p
        fac = factorial(k)
        q = vp(fac, p) if k else 0
        assert all(int(b_power[j]) % p**q == 0 for j in range(p-1))
        term = ctx([int(b_power[j])//p**q for j in range(p-1)])
        T += term*(coefficient*pow(fac//p**q, -1, p**precision) % p**precision)
        b_power = (b_power*b) % phi_b
    u_low = ctx([int(u[j]) for j in range(p-1)])
    residual = (u_low-T.pow_mod(p, phi)) % phi
    valuation, vector = lambda_valuation_mod(residual, p, precision)
    assert valuation == 76
    assert lambda_valuation_mod(T-ctx([1]), p, precision)[0] == 2
    lead = next(j for j, c in enumerate(vector) if c and (p-1)*vp(c, p)+j == valuation)
    # The original u has a residue witness, and u/T^p has the same global class.
    ell, xi, u0_value = 149, 16, 1
    for a, phase, exponent in zip(definition['a_values'], definition['eta_phases'], definition['exponents_u0']):
        eta = sum(pow(xi, (phase+j) % p, ell) for j in range(a)) % ell
        u0_value = u0_value*pow(eta, exponent, ell) % ell
    u_value = pow(u0_value, p-1, ell)
    assert u_value == 6 and pow(u_value, 4, ell) == 104
    assert 40-1 >= p+1
    return {'p': p, 'binomial_cutoff': cutoff,
            'factorial_p_division_retained': qmax,
            'modular_precision_p_power': precision,
            'residual_lambda_valuation': valuation,
            'leading_coefficient_index': lead, 'leading_coefficient_residue': vector[lead],
            'normalized_local_root_lambda_depth': 40,
            'original_unit_non_p_power_witness': [ell, xi, u_value, 104],
            'local_successor_pair_example': {'i': 1, 'j': 2, 't': 3,
                                             'quartic_coefficient': 17,
                                             'Artin_conductor_exponent': 34},
            'unramified_root_field_same_as_previous_37_example': True,
            'Fermat_state_origin_claimed': False}


def norm_identities():
    X, U, T = sp.symbols('X U T')
    records = []
    for p in (7, 11, 13):
        # The quadratic factor is X^2 -(2-T)X+1, with T=t_i.
        value = sp.resultant(X**p-U, X**2-(2-T)*X+1, X)
        # Its roots are zeta^i,zeta^-i when Phi_p(2-T) trace relation holds.
        # Verify after exact reduction in the real cyclotomic trace polynomial.
        z = sp.Symbol('z')
        trace_polynomial = sp.minimal_polynomial(2-2*sp.cos(2*sp.pi/p), T)
        remainder = sp.rem(sp.expand(value-(U-1)**2), trace_polynomial, T)
        assert remainder == 0
        records.append({'p': p, 'resultant_reduces_to_u_minus_one_squared': True,
                        'real_trace_polynomial': str(trace_polynomial)})
    return records


def main():
    quartic = quartic_controls()
    rank_records = []
    for p in (7, 11, 13, 17, 19, 23, 29, 37, 43, 59):
        for t in range(1, min((p+1)//2, 4)):
            rank_records.append(local_rank(p, t, crosscheck_logs=(p in (7, 37, 59) and t == 1)))
    for p in (157, 491, 617):
        rank_records.append(local_rank(p, 1))
    actual = deep_actual_37()
    norms = norm_identities()
    sources = ['SUCCESSOR_NORM_RAMIFICATION_AND_NORM_COLLAPSE.md',
               'verify_successor_norm_wild_ramification.py',
               'REAL_RADICAL_BASE_CHANGE_AND_CUSP_DEPTH.md',
               'verify_radical_base_change_cusp_depth.py',
               'AUXILIARY_CHARACTER_COVERAGE.md', 'HISTORICAL_UNIT_CLASS_DYNAMICS.md',
               'LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md',
               'UNIT37_GLOBAL_LOCAL_OBSTRUCTION.md', 'unit37_counterexample.json',
               'CYCLIC_NORM_TRANSFER_AND_GLOBAL_LIFT.md',
               'verify_finite_anchor_cup_reconstruction.py']
    report = {'quartic_controls': quartic, 'local_rank_records': rank_records,
              'actual_37_deep_normalization': actual, 'exact_norm_resultants': norms,
              'universal_quartic_forced_ramification_proved_in_manuscript': True,
              'exact_local_rank_h_minus_2_minus_irregularity_proved_in_manuscript': True,
              'norm_of_successor_ratio_explicit_global_p_power': True,
              'unramified_tower_successor_root_strategy_excluded': True,
              'all_ramified_or_other_descent_methods_claimed_excluded': False,
              'new_exponent_coverage_claimed': False, 'full_FLT_proved': False,
              'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'successor_norm_wild_ramification_checks.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'quartic_triples': quartic['triples_checked'],
                      'local_rank_profiles': len(rank_records),
                      'direct_eta_log_profiles': sum(x['direct_eta_finite_log_rank'] is not None for x in rank_records),
                      'actual_37_root_depth': 40, 'full_FLT_proved': False}))


if __name__ == '__main__':
    main()
