"""Two-gap support retention controls; no uniform integer seed is proved.

Formal active configurations below are algebra controls, not Fermat states.
"""

from hashlib import sha256
import json
from math import comb
from pathlib import Path
from random import Random

from flint import nmod_mat
from sympy import primerange

from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_support_matrix import completed_coefficients
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_state_product_and_cup_radical_limit import check_rank_one_59


ROOT = Path(__file__).resolve().parent
RNG = Random(20261114)


def multiply_polynomials(p,a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] = (out[i+j]+x*y) % p
    return out


def interpolate_power(p,values,start,target):
    """Coefficients c_j with sum c_j*u^(start+j)=u^target on values."""
    out = [0]*len(values)
    for i,u in enumerate(values):
        numerator,denominator = [1],1
        for j,v in enumerate(values):
            if i == j:continue
            numerator = multiply_polynomials(p,numerator,[(-v) % p,1])
            denominator = denominator*(u-v) % p
        scalar = pow(u,target-start,p)*pow(denominator,-1,p) % p
        for j,c in enumerate(numerator):
            out[j] = (out[j]+scalar*c) % p
    return out


def power_span_controls():
    ranks = interpolations = zero_weight_positions = 0
    for p in primerange(11,72):
        n = p-1
        squares = sorted({b*b % p for b in range(1,p)})
        for _ in range(16):
            level_count = RNG.randrange(1,min(6,len(squares))+1)
            levels = RNG.sample(squares,level_count)
            u = [RNG.choice(levels) for b in range(n)]
            # Explicitly ensure every selected level has nonzero weight.
            u[:level_count] = levels
            w = [RNG.randrange(p) for b in range(n)]
            w[:level_count] = [RNG.randrange(1,p) for j in levels]
            actual_levels = sorted({v for v,a in zip(u,w) if a})
            assert len(actual_levels) == level_count
            start = RNG.randrange(-p,p)
            q = RNG.randrange(1,min(n,level_count+3)+1)
            rows = [[a*pow(v,start+j,p) % p for j in range(q)] for v,a in zip(u,w)]
            assert nmod_mat(rows,p).rank() == min(q,level_count)
            ranks += 1
            zero_weight_positions += sum(a == 0 for a in w)
            for target in (-p,-3,0,1,p+2):
                coefficients = interpolate_power(p,actual_levels,start,target)
                assert all((a*pow(v,target,p)-sum(c*a*pow(v,start+j,p)
                                                for j,c in enumerate(coefficients))) % p == 0
                           for v,a in zip(u,w))
                interpolations += 1
    return {'consecutive_power_rank_controls':ranks,
            'all_integer_target_power_interpolations':interpolations,
            'zero_weight_positions_included':zero_weight_positions}


def even_coefficients(p,V,b,t,correction):
    if t == 0:
        assert correction == 0
        return {j:0 for j in range(2,p-1,2)}
    return {j:(pow(b,j,p)*sum(comb(s,j)*v*pow(-b*t,s-j,p)
                              for s,v in V.items() if s > j)
               -correction*pow(t,-j,p)) % p
            for j in range(2,p-1,2)}


def first_forbidden_frequency(p,E,rows):
    for j in range(2,p-1,2):
        for k in range(p-1):
            if k in E:continue
            coefficient = -sum(rows[b][j]*pow(b,-k,p) for b in range(1,p)) % p
            if coefficient:
                return {'row':j,'frequency':k,'coefficient':coefficient}
    return None


def profile_controls():
    controls = []
    interpolation_checks = 0
    for p in (17,19,23,29,31,37,43,59,71,101):
        for r in range(1,4):
            for L in range(0,min(16,p-3),2):
                candidates = list(range(L+2*r+4,p-4-2*r,2))
                if not candidates:continue
                for repeat in range(4):
                    S = RNG.choice(candidates)
                    assert (p-3-S)//2 >= r+1 and (S-L)//2-1 >= r+1
                    E = set(RNG.sample([k for k in range(2,p-1,2) if k != S],r))
                    V = {0:0,S:RNG.randrange(1,p)}
                    for k in range(2,L+1,2):V[k] = RNG.randrange(p)
                    V[0] = -sum(v for k,v in V.items() if k) % p
                    t,correction = {},{}
                    # Include arbitrary high positions, actual parity, and nonzero corrections.
                    for b in range(1,(p+1)//2):
                        value = RNG.randrange(p)
                        t[b],t[p-b] = value,(-value) % p
                        lam = RNG.randrange(p) if value else 0
                        correction[b] = correction[p-b] = lam
                    if not any(t.values()):t[1],t[p-1]=1,p-1
                    rows = {b:even_coefficients(p,V,b,t[b],correction[b]) for b in range(1,p)}
                    forbidden = first_forbidden_frequency(p,E,rows)
                    assert forbidden is not None
                    top_j = list(range(S+2,p-1,2))
                    top_rank = nmod_mat([[rows[b][j] for j in top_j] for b in range(1,p)],p).rank()
                    M = len({t[b]*t[b] % p for b in range(1,p) if correction[b]})
                    assert top_rank == min(len(top_j),M)
                    dense = [V.get(k,0) for k in range(p-2)]
                    if repeat == 0 and L in (0,4):
                        b = next(b for b in range(1,p) if t[b])
                        direct = completed_coefficients(p,dense,b,t[b],correction[b])
                        assert all(direct[j] == rows[b][j] for j in range(2,p-1,2))
                        interpolation_checks += 1
                    controls.append({'p':p,'r':r,'L':L,'S':S,'allowed_even_weights':sorted(E),
                                     'active_positions':sum(bool(t[b]) for b in t),
                                     'nonzero_correction_positions':sum(bool(correction[b]) for b in correction),
                                     'top_correction_rank':top_rank,'forbidden_witness':forbidden})
    return {'nonhigh_formal_profiles_rejected':len(controls),
            'independent_complete_source_row_interpolations':interpolation_checks,
            'models':controls}


def count_character_controls():
    count = 0
    for p in primerange(7,102):
        for size in range(1,p):
            A = set(RNG.sample(list(range(1,p)),size))
            S = RNG.choice(list(range(2,p-1,2)))
            coefficient = -sum(pow(b,S,p)*pow(b,-S,p) for b in A) % p
            assert coefficient == -size % p and coefficient
            count += 1
    return {'nonempty_active_set_weight_S_coefficients':count,
            'uses_active_count_less_than_characteristic':True}


def formal_boundaries():
    p,n,k=59,58,44
    results = []
    for S,m in ((2,13),(44,29)):
        V = [0]*(p-2)
        V[0],V[S] = p-1,1
        nonzero = {}
        for b in range(1,p):
            t = pow(b,m,p)
            row = completed_coefficients(p,V,b,t,0)
            for j in range(1,p-1):
                allowed = k if j % 2 == 0 else p-k
                coefficient = row[j]*pow(b,-allowed,p) % p
                if j not in nonzero:nonzero[j] = coefficient
                assert coefficient == nonzero[j]
        if S == 2:
            assert nonzero[1] == p-2 and all(not nonzero[j] for j in range(2,p-1))
        results.append({'p':p,'actual_allowed_even_spectrum':[44],
                        'V_positive_weight':S,'t_exponent':m,
                        'all_58_positions_active':True,
                        'all_full_even_and_odd_spectrum_constraints_pass':True,
                        'nonzero_coefficient_rows':[j for j,c in nonzero.items() if c],
                        'actual_global_Fermat_state_constructed':False})
    return results


def actual_spectrum_census():
    old = json.loads((ROOT/'general_root_ideal_cup_correction_checks.json').read_text(encoding='utf-8'))
    expected = {row['p']:row['indices'] for row in old['actual_spectra']['rows']}
    count = 0
    rows = []
    for p in primerange(7,10001):
        J = bernoulli_indices(p)
        assert J == expected.get(p,[])
        count += 1
        if not J:continue
        r,L = len(J),max(J)
        eligible = L+4*r+9 <= p
        row = {'p':p,'irregular_indices':J,'r':r,'max_index':L,'two_gap_eligible':eligible}
        if eligible:
            cutoff,S = p-9-4*r,p-5-2*r
            zeros = list(range(cutoff+2,S,2))+list(range(S+2,p-1,2))
            assert L <= cutoff < S and S not in J
            assert (p-3-S)//2 == (S-cutoff)//2-1 == r+1
            assert len(zeros) == len(set(zeros)) == 2*r+2
            assert not set(zeros) & set(J) and S not in zeros
            row.update({'low_free_cutoff':cutoff,'chosen_regular_S':S,
                        'top_zero_band_even_rows':(p-3-S)//2,
                        'isolated_S_even_rows':(S-cutoff)//2-1,
                        'forced_zero_regular_unit_lines':2*r+2,'zero_weights':zeros,
                        'all_lower_regular_symbols_free':True})
        else:
            assert len(J) == 1 and p-3 not in J
            row['previous_single_character_top_regular_symbol_applies'] = True
        rows.append(row)
    excluded = [(row['p'],row['irregular_indices']) for row in rows if not row['two_gap_eligible']]
    assert count == 1226 and len(rows) == 497
    assert excluded == [(37,[32]),(67,[58]),(877,[868]),(9311,[9300])]
    return {'independently_rebuilt_all_primes':count,'irregular_spectra':len(rows),
            'all_irregular_directions':sum(row['r'] for row in rows),
            'two_gap_spectra':sum(row['two_gap_eligible'] for row in rows),
            'two_gap_directions':sum(row['r'] for row in rows if row['two_gap_eligible']),
            'excluded':excluded,'rows':rows,
            'integer_seed_verified_for_all_these_new_symbol_patterns':False}


def actual_59_control():
    old = json.loads((ROOT/'state_product_and_cup_radical_limit_checks.json').read_text(encoding='utf-8'))
    actual = check_rank_one_59()
    assert json.loads(json.dumps(actual)) == old['arithmetic_boundary_59']
    assert bernoulli_indices(59) == [44]
    p,ell,xi = 59,709,551
    weights = list(range(2,p-1,2))
    symbol_pairs = circular_symbols(p,ell,xi,[-k for k in weights])
    values = [digit for residue,digit in symbol_pairs]
    lookup = {pow(xi,j,ell):j for j in range(p)}
    eta_digits = {}
    for i in range(1,p):
        eta = pow(xi,(1-i)*pow(2,-1,p) % p,ell)*(1-pow(xi,i,ell))*pow(1-xi,-1,ell) % ell
        eta_digits[i] = lookup[pow(eta,(ell-1)//p,ell)]
    for k,digit in zip(weights,values):
        direct = sum(pow(i,-k,p)*eta_digits[i] for i in range(1,(p+1)//2)) % p
        fourier = -sum(pow(i,-k,p)*eta_digits[i] for i in range(1,p)) % p
        assert digit == direct and fourier == -2*digit % p
    assert values[weights.index(44)] == actual['D_44'] == 30
    zeros = [48,50,54,56]
    regular_bad = [k for k,D in zip(weights,values) if k in zeros and D]
    assert regular_bad
    # An explicitly specified Kummer dual functional; not an auxiliary prime.
    V = {k:int(k in (44,52)) for k in weights}
    assert V[44] == V[52] == 1
    assert all(not V[k] for k in zeros)
    return {'p':p,'actual_irregular_spectrum':[44],'S':52,'L':46,'r':1,
            'unramified_radical_dimension_from_recomputed_class_and_symbol_inputs':1,
            'example_dual_functional_positive_V_coefficients':{'44':1,'52':1},
            'two_gap_pattern_finite_prime_found':False,
            'forced_zero_regular_lines':4,'zero_weights':zeros,
            'lower_regular_symbols_may_be_nonzero':True,
            'density_lower_bound':'(1-1/59)^3/(58*59^4)',
            'Kummer_relative_degree_for_optimized_conditions':59**7,
            'density_improvement_factor_over_all_other_regular_zero_draft':59**22,
            'previous_integer_seed_ell':ell,'xi':xi,
            'actual_709_D_by_weight':dict(zip(weights,values)),
            'actual_709_root_of_unity_symbol_by_weight':dict(zip(weights,[residue for residue,digit in symbol_pairs])),
            'negative_weight_input_and_all_28_direct_eta_Fourier_checks':True,
            'actual_709_regular_weights_violating_zero_pattern':regular_bad,
            'same_prime_can_be_used_in_two_gap_theorem':False}


def main():
    spans = power_span_controls()
    profiles = profile_controls()
    character = count_character_controls()
    boundaries = formal_boundaries()
    census = actual_spectrum_census()
    actual = actual_59_control()
    sources = ['SECOND_CASE_TWO_GAP_VANDERMONDE_RETENTION.md','verify_second_case_two_gap_vandermonde.py',
               'SECOND_CASE_COMPLETED_SUPPORT_MATRIX.md','verify_second_case_support_matrix.py',
               'SECOND_CASE_CONJUGATE_PRIME_DESCENT.md','AUXILIARY_CHARACTER_COVERAGE.md',
               'verify_second_case_involution_descent.py','verify_second_case_sparse_dilation_seed.py',
               'verify_state_product_and_cup_radical_limit.py','state_product_and_cup_radical_limit_checks.json',
               'general_root_ideal_cup_correction_checks.json','SYMMETRIC_PRODUCT_CHARACTER_COVER.md']
    sources += ['EXPONENT_59_REGULAR_COVER_AND_IDEAL_DESCENT.md',
                'verify_exponent_59_cover_descent.py','exponent_59_cover_descent_checks.json']
    report = {'power_span_lemma':spans,'full_matrix_profile_controls':profiles,
              'active_set_character_coefficient':character,'formal_boundary_models':boundaries,
              'actual_spectrum_census':census,'actual_59':actual,
              'scope':'Two-gap dimension-based support retention and compatible detecting Frobenius conditions; integer entry not supplied.',
              'uniform_integer_seed_proved':False,'all_second_case_exponents_closed':False,
              'new_continuous_exponent_range':False,'full_FLT_proved':False,
              'source_sha256':{name:sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/'second_case_two_gap_vandermonde_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'power_rank_controls':spans['consecutive_power_rank_controls'],
                      'all_integer_power_interpolations':spans['all_integer_target_power_interpolations'],
                      'nonhigh_formal_profiles_rejected':profiles['nonhigh_formal_profiles_rejected'],
                      'full_source_row_interpolations':profiles['independent_complete_source_row_interpolations'],
                      'active_set_Fourier_checks':character['nonempty_active_set_weight_S_coefficients'],
                      'independently_rebuilt_primes':census['independently_rebuilt_all_primes'],
                      'two_gap_spectra':census['two_gap_spectra'],
                      'two_gap_directions':census['two_gap_directions'],
                      'actual_709_does_not_meet_two_gap_pattern':bool(actual['actual_709_regular_weights_violating_zero_pattern']),
                      'full_FLT_proved':False}))


if __name__ == '__main__':
    main()
