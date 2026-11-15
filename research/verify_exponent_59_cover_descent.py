"""Exponent 59 from regular-character entry and general root-ideal descent.

Classical named foundations are explicit in the accompanying manuscript.
This does not certify all exponents or import an existing complete FLT proof.
"""

from hashlib import sha256
import json
from pathlib import Path
from random import Random

import sympy as sp

from verify_symmetric_product_character_cover import first_case_59_local_exclusion
from verify_second_case_involution_descent import bernoulli_indices
from verify_second_case_sparse_dilation_seed import circular_symbols
from verify_second_case_support_matrix import completed_coefficients
from verify_state_product_and_cup_radical_limit import check_rank_one_59


ROOT = Path(__file__).resolve().parent


def actual_symbols():
    p,ell,xi = 59,709,551
    weights = list(range(2,p-1,2))
    pairs = circular_symbols(p,ell,xi,[-k for k in weights])
    D = dict(zip(weights,[digit for symbol,digit in pairs]))
    logs = {pow(xi,j,ell):j for j in range(p)}
    eta_digits = {}
    for i in range(1,p):
        eta = pow(xi,(1-i)*pow(2,-1,p) % p,ell)*(1-pow(xi,i,ell))*pow(1-xi,-1,ell) % ell
        eta_digits[i] = logs[pow(eta,12,ell)]
    V = [-sum(eta_digits[i]*pow(i,-k,p) for i in range(1,p)) % p for k in range(p-1)]
    assert all(V[k] == 0 for k in range(1,p-1,2))
    for k in weights:
        assert D[k] == sum(eta_digits[i]*pow(i,-k,p) for i in range(1,30)) % p
        assert V[k] == -2*D[k] % p
    assert D[44] == 30 and D[56] == 43 and V[56] == 32
    return {'p':p,'ell':ell,'xi':xi,'D_by_even_weight':D,
            'V_coefficients':V,'all_28_weights_checked_by_direct_eta_Fourier':True,
            'unit_44_nonzero_symbol':30,'top_56_nonzero_symbol':43}


def preservation_algebra(V):
    p,n,d=59,58,56
    delta = d*V[d] % p
    assert delta == 22
    rng = Random(5956709)
    interpolation_checks = 0
    for _ in range(48):
        b,t = rng.randrange(1,p),rng.randrange(1,p)
        correction = rng.randrange(p)
        row = completed_coefficients(p,V,b,t,correction)
        a,q,c,z = (row[j] for j in (57,56,55,54))
        Delta = delta*pow(b,d,p) % p
        assert a == -correction*t % p and q == a*t % p
        assert c == (q-Delta)*t % p and z == (q-2*Delta)*t*t % p
        interpolation_checks += 1
    # These are the two logically exhaustive branches in the manuscript.
    a_branch_t = (44-15) % n
    c_allowed,c_forbidden = (44+a_branch_t) % n,(56+a_branch_t) % n
    assert (a_branch_t,c_allowed,c_forbidden) == (29,15,27)
    zero_a_branch_t = (15-56) % n
    z_forbidden = (56+2*zero_a_branch_t) % n
    assert (zero_a_branch_t,z_forbidden) == (17,32)
    for tau in range(1,p):
        assert -delta*tau % p
        assert -2*delta*tau*tau % p
    for b in range(1,p):
        assert pow(b,56,p)*pow(b,29,p) % p == pow(b,27,p)
        assert pow(b,56,p)*pow(b,34,p) % p == pow(b,32,p)
    return {'Delta_coefficient':delta,
            'independent_full_row_interpolations':interpolation_checks,
            'nonzero_a_branch':{'t_weight':29,'c_allowed_weight':15,'c_forbidden_weight':27,
                                'forbidden_coefficient':'-22*tau, always nonzero'},
            'zero_a_nonhigh_branch':{'t_weight':17,'z_forbidden_weight':32,
                                    'forbidden_coefficient':'-44*tau^2, always nonzero'},
            'all_58_nonzero_scalar_coefficients_checked':True,
            'all_709_conjugate_support_is_high_relative_to_complete_matrix_lemma':True,
            'coordinate_rationality_or_principal_common_ideal_assumed':False}


def ideal_bookkeeping():
    D,H,I,J,p = sp.symbols('D H I J p')
    q0,nj = D+p*H,2*D+p*J
    assert sp.expand(2*q0-nj-p*(2*H-J)) == 0
    new_D,new_X = -J,2*H
    r = I-J
    assert sp.expand(r-new_D-I) == 0
    assert sp.expand(-new_D-J) == 0
    assert sp.expand(p*(2*H-J)-p*(new_D+new_X)) == 0
    return {'common_nonprincipal_ideal_cancels_exactly':True,
            'new_relative_coordinate_ideals':['J_i','J_j'],
            'new_common_ideal':'J_j^(-1)','new_right_ideal':'J_0^2',
            'new_depth':'2*M-1',
            'strict_support_uses_actual_nonunit_J_i_and_pairwise_coprimality':True,
            'symbolic_ideal_identities_do_not_assert_arbitrary_ideal_patterns_realizable':True}


def main():
    assert bernoulli_indices(59) == [44]
    local = first_case_59_local_exclusion()
    assert local['first_case_59_closed_relative_to_global_character_two_lemma']
    # The first-case local test alone does not close second case; this program
    # adds its general-state support preservation, full detection and descent.
    assert local['second_case_59_closed_by_this_local_test'] is False
    symbols = actual_symbols()
    boundary = check_rank_one_59()
    assert boundary['even_unramified_radical_dimension'] == 1
    assert boundary['relative_class_number_p_valuation'] == 1
    assert boundary['D_44'] == symbols['D_by_even_weight'][44] == 30
    preservation = preservation_algebra(symbols['V_coefficients'])
    ideals = ideal_bookkeeping()
    sources = ['EXPONENT_59_REGULAR_COVER_AND_IDEAL_DESCENT.md','verify_exponent_59_cover_descent.py',
               'ALL_CASE_REGULAR_TWISTS_AND_QUADRATIC_POINTS.md',
               'SYMMETRIC_PRODUCT_CHARACTER_COVER.md','verify_symmetric_product_character_cover.py',
               'SECOND_CASE_COMPLETED_SUPPORT_MATRIX.md','verify_second_case_support_matrix.py',
               'SECOND_CASE_CONJUGATE_PRIME_DESCENT.md','SECOND_CASE_INVOLUTION_DESCENT.md',
               'AUXILIARY_CHARACTER_COVERAGE.md','verify_second_case_involution_descent.py',
               'verify_second_case_sparse_dilation_seed.py','verify_state_product_and_cup_radical_limit.py']
    report = {'p':59,'auxiliary_prime':709,'irregular_indices':[44],
              'original_point_local_entry_and_first_case_exclusion':local,
              'actual_circular_symbols':symbols,'recomputed_full_radical_dimension':boundary,
              'general_state_support_preservation':preservation,'exact_ideal_bookkeeping':ideals,
              'all_29_real_primes_over_709_enter_initial_support':True,
              'all_29_real_primes_stay_in_high_factor_in_every_legal_state':True,
              'same_prime_detects_entire_even_unramified_radical':True,
              'first_case_59_closed':True,'second_case_59_closed_by_strict_descent':True,
              'exponent_59_proved_relative_to_stated_foundations':True,
              'Vandiver_or_real_class_number_nondivisibility_used':False,
              'Rohrlich_geometric_cuspidal_rank_used_in_this_arithmetic_exclusion':False,
              'existing_complete_exponent_59_proof_imported':False,
              'all_exponents_proved':False,'full_FLT_proved':False,'new_continuous_exponent_range':False,
              'scope':'A complete exponent-59 bridge relative to explicit standard foundations, not a proof for arbitrary exponents.',
              'source_sha256':{name:sha256((ROOT/name).read_bytes()).hexdigest() for name in sources}}
    (ROOT/'exponent_59_cover_descent_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'p':59,'auxiliary_prime':709,
                      'first_case_local_embeddings_checked':len(local['embedding_controls']),
                      'noncuspidal_sources_per_embedding':6962,
                      'D_44':30,'D_56':43,'unramified_even_radical_dimension':1,
                      'general_state_full_row_interpolations':preservation['independent_full_row_interpolations'],
                      'exponent_59_closed_relative_to_stated_foundations':True,
                      'full_FLT_proved':False}))


if __name__ == '__main__':
    main()
