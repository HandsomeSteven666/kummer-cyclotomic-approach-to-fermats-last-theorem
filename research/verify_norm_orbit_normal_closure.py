"""Exact finite witnesses for the norm-orbit normal-closure manuscript.

These computations do not establish arithmetic specialization or total
ramification: the manuscript proves those using commuting lifts and Kummer
duality. The formal factor model supplies an independent rank check.
"""
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import json

import sympy as sp
from verify_norm_pencil_covers import Cyclotomic
from verify_successor_norm_wild_ramification import direct_logs

ROOT = Path(__file__).resolve().parent
PRIMES = (7, 11, 13, 17, 19, 23, 29, 37, 43, 59, 73, 97)


def rank_mod(rows, p):
    a = [[int(x) % p for x in row] for row in rows]
    if not a:
        return 0
    rank = 0
    for col in range(len(a[0])):
        pivot = next((r for r in range(rank, len(a)) if a[r][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inverse = pow(a[rank][col], -1, p)
        a[rank] = [x * inverse % p for x in a[rank]]
        for r in range(rank + 1, len(a)):
            scalar = a[r][col]
            if scalar:
                a[r] = [(x - scalar*y) % p
                        for x, y in zip(a[r], a[rank])]
        rank += 1
        if rank == len(a):
            break
    return rank


def weighted_integer_orbits():
    records, coefficient_checks, pair_count = [], 0, 0
    for p in PRIMES:
        hash_values = []
        for i, j in combinations(range(1, (p + 1)//2), 2):
            constant = 2*(i*i-j*j)
            linear = 6*(i*i-j*j)
            assert constant % p and linear % p
            quotients = []
            for m in (2, 3):
                total = sum(s**m for s in range(p))
                assert total % p == 0
                expected = ([constant]*p if m == 2
                            else [linear*a for a in range(p)])
                integer = [((a-i) % p)**m + ((a+i) % p)**m
                           - ((a-j) % p)**m - ((a+j) % p)**m
                           for a in range(p)]
                difference = [u-v for u, v in zip(integer, expected)]
                assert all(x % p == 0 for x in difference)
                quotients.append({'m': m, 'constant_exponent_over_p': total//p,
                                  'linear_factor_quotients': [x//p for x in difference]})
                coefficient_checks += p
            hash_values.append(sha256(json.dumps(quotients).encode()).hexdigest())
            pair_count += 1
        orders = []
        for m in range(p-1):
            coefficients = [1]*p if m == 0 else [s**m % p for s in range(p)]
            at_one = [sum(coefficients[s]*comb(s, n) for s in range(n, p)) % p
                      for n in range(p)]
            order = next(n for n, value in enumerate(at_one) if value)
            assert order == p-1-m
            orders.append(order)
        records.append({'p': p, 'pairs': len(hash_values),
                        'integer_pth_power_quotient_hashes': hash_values,
                        'P_m_orders_for_m_0_through_p_minus_2': orders})
    return {'records': records, 'pair_count': pair_count,
            'integer_coefficient_checks': coefficient_checks}


def formal_factor_orbit_ranks():
    """Model p factors modulo their product, plus a nontrivial constant.

    It cannot prove the arithmetic lower bound by itself. The class of F1
    might a priori vanish after evaluation; the manuscript rules that out.
    """
    records = []
    for p in (7, 11, 13, 17, 23, 37, 59):
        for i, j in ((1, 2), (1, (p-1)//2)):
            e = [[int(a == (s-i) % p) + int(a == (s+i) % p)
                  - int(a == (s-j) % p) - int(a == (s+j) % p)
                  for s in range(p)] for a in range(p)]
            # Quotient by the all-ones relation: f_(p-1)=-sum_(a<p-1) f_a.
            rows = [[(e[a][s]-e[-1][s]) % p for s in range(p)]
                    for a in range(p-1)] + [[1]*p]
            assert rank_mod(e, p) == p-2
            assert rank_mod(rows, p) == p-3
            m2 = [sum(row[s]*s*s for s in range(p)) % p for row in rows]
            m3 = [sum(row[s]*s**3 for s in range(p)) % p for row in rows]
            assert not any(m2) and any(m3)
            # q_j=Delta^(d-j)r_0, in the SAME factor model.
            tower = []
            for j0 in range(1, p-2):
                cols = []
                for j1 in range(1, j0+1):
                    m = p-3-j1
                    cols.append([sum((-1)**(m-s)*comb(m, s)*row[s]
                                     for s in range(m+1)) % p for row in rows])
                basis_rows = list(zip(*cols))
                assert rank_mod(basis_rows, p) == j0
                tower.append(j0)
            records.append({'p': p, 'i': i, 'j': j,
                            'unquotiented_factor_rank': p-2,
                            'rank_after_norm_relation_including_constant': p-3,
                            'explicit_finite_difference_tower_ranks': tower,
                            'arithmetic_specialization_claimed_from_formal_model': False})
    return records


def matrix_group_filtration():
    records = []
    for p in PRIMES:
        n = p-2
        # J^a= sum_k binom(a,k)L^k, so inspect every diagonal coefficient.
        pth_power = [comb(p, k) % p for k in range(1, n)]
        norm = [sum(comb(a, k) for a in range(k, p)) % p for k in range(n)]
        assert not any(pth_power) and not any(norm)
        # Lower central subgroup ranks: image L, image L^2, ... .
        ranks = []
        for q in range(1, n+1):
            power = [[int(col == row+q) for col in range(n)] for row in range(n)]
            actual = rank_mod(power, p)
            assert actual == n-q
            ranks.append(actual)
        # [S,T] cyclically generates image L: T is the last basis vector.
        chain = [[int(row == n-1-q) for q in range(1, n)] for row in range(n)]
        assert rank_mod(chain, p) == n-1
        quotients = [{'j': j, 'order': str(p**(j+2)),
                      'nilpotency_class': j+1, 'new_degree_over_previous': p}
                     for j in range(1, p-2)]
        records.append({'p': p, 'Jordan_block_size': n,
                        'Jordan_pth_power_is_identity': True,
                        'Jordan_norm_operator_is_zero': True,
                        'lower_central_ranks_starting_at_gamma_2_then_terminal_zero': ranks,
                        'group_order': str(p**(p-1)), 'group_exponent': p,
                        'nilpotency_class': p-2, 'derived_length': 2,
                        'center_order': p, 'center_tower_quotients': quotients})
    return records


def exact_norms_and_actual_37():
    norms = []
    for p in (7, 11, 13):
        field = Cyclotomic(p)
        # Use x=2. This verifies the exact rational identity's specialization,
        # not the theorem's c,1-c Kummer independence (c=2^p would fail it).
        x = 2*field.one
        for i, j in ((1, 2), (1, (p-1)//2)):
            ti = field.mul(field.one-field.powers[i], field.one-field.powers[-i % p])
            tj = field.mul(field.one-field.powers[j], field.one-field.powers[-j % p])
            constant = field.mul(tj, field.inv(ti))
            product = field.one
            for s in range(p):
                xs = field.mul(field.powers[s], x)
                numerator = field.mul(xs-field.powers[i], xs-field.powers[-i % p])
                denominator = field.mul(xs-field.powers[j], xs-field.powers[-j % p])
                product = field.mul(product, field.mul(constant, field.mul(numerator, field.inv(denominator))))
            constant_power = field.one
            for _ in range(p):
                constant_power = field.mul(constant_power, constant)
            assert product == constant_power
            norms.append({'p': p, 'i': i, 'j': j, 'exact_norm_identity_at_x_2': True,
                          'independence_claimed_for_x_2': False})
    p, a, b, t = 37, 1, 2, 3
    ring, logs = direct_logs(p)

    def log_eta(j):
        j %= p
        assert j
        return logs[min(j, p-j)]

    log_c = (log_eta(a-t)+log_eta(a+t)-2*log_eta(a)
             -log_eta(b-t)-log_eta(b+t)+2*log_eta(b))
    log_d = (2*log_eta(t)+log_eta(b-a)+log_eta(b+a)-2*log_eta(a)
             -log_eta(b-t)-log_eta(b+t))
    rows = [[int(log_c[m]), int(log_d[m])] for m in (4, 8)]
    assert rows == [[17, 27], [11, 11]]
    determinant = (rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]) % p
    assert determinant == 1
    bernoulli_zero_indices = [m for m in range(2, p-1, 2)
                             if int(sp.bernoulli(m).p) % p == 0]
    assert bernoulli_zero_indices == [32]
    rho = (p-1)//2-2-len(bernoulli_zero_indices)
    assert rho == 15
    return {'exact_norm_specializations': norms,
            'actual_37': {'finite_log_rows_weights_4_8': rows, 'determinant': determinant,
                          'rank': p-3, 'nilpotency_class': p-2,
                          'normal_closure_degree_over_K_and_local_ramification': str(p**(p-1)),
                          'new_degree_over_M_and_local_ramification': str(p**(p-3)),
                          'fixed_saturation_rank': rho,
                          'total_local_ramification_over_fixed_saturation_base_k': str(p**(rho+p-3)),
                          'these_degrees_are_theorem_consequences_not_number_field_enumerations': True,
                          'rational_integer_Fermat_counterexample_claimed': False}}


def ordinary_branch_residues():
    records = []
    total = 0
    for p in PRIMES:
        if p < 11:
            continue
        count = 0
        residues = set()
        for a, b in combinations(range(1, (p+1)//2), 2):
            for t in range(1, p):
                if t in (a, p-a, b, p-b):
                    continue
                denominator = a*a*(b*b-t*t) % p
                c = b*b*(a*a-t*t)*pow(denominator, -1, p) % p
                d = t*t*(b*b-a*a)*pow(denominator, -1, p) % p
                assert c and d and (c+d) % p == 1
                assert pow(c, p, p) == c and (c-1) % p
                residues.add(c)
                count += 1
        total += count
        records.append({'p': p, 'ordinary_triplets': count,
                        'distinct_c_residues': sorted(residues),
                        'all_x_and_x_minus_zeta_powers_are_local_units': True})
    return {'records': records, 'triplets_checked': total,
            'arbitrary_extension_valuation_invariance_proved_in_manuscript': True}


def main():
    moments = weighted_integer_orbits()
    ranks = formal_factor_orbit_ranks()
    groups = matrix_group_filtration()
    actual = exact_norms_and_actual_37()
    residues = ordinary_branch_residues()
    sources = ['NORM_ORBIT_NORMAL_CLOSURE_AND_MAXIMAL_CLASS.md',
               'verify_norm_orbit_normal_closure.py',
               'SECOND_STEP_NONABELIAN_OBSTRUCTION.md',
               'verify_abelian_saturation_second_step.py',
               'FIXED_CIRCULAR_SATURATION_AND_FIRST_SUCCESSOR.md',
               'EXPLICIT_THIRD_NILPOTENT_COVER_AND_TWISTS.md',
               'verify_successor_norm_wild_ramification.py',
               'verify_norm_pencil_covers.py']
    report = {'integer_moments_and_polynomial_orders': moments,
              'formal_factor_model_ranks': ranks,
              'matrix_group_filtrations': groups,
              'exact_arithmetic_controls': actual,
              'ordinary_branch_high_factor_failure': residues,
              'arithmetic_orbit_rank_and_group_proved_in_manuscript': True,
              'full_higher_ramification_filtration_computed': False,
              'state_preserving_strict_global_descent_proved': False,
              'new_exponent_coverage_claimed': False, 'full_FLT_proved': False,
              'source_sha256': {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'norm_orbit_normal_closure_checks.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'integer_moment_pairs': moments['pair_count'],
                      'integer_coefficient_checks': moments['integer_coefficient_checks'],
                      'formal_orbit_models': len(ranks), 'group_filtrations': len(groups),
                      'exact_norm_controls': len(actual['exact_norm_specializations']),
                      'ordinary_residue_triplets': residues['triplets_checked'],
                      'actual_37': actual['actual_37'], 'full_FLT_proved': False}))


if __name__ == '__main__':
    main()
