"""Character-selected covers of the Fermat curve and exact Q-descent data.

Rohrlich's geometric relation theorem and Herbrand are stated foundations.
This program does not determine global noncuspidal rational points.
"""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from flint import nmod_mat
from sympy import primitive_root

from verify_norm_pencil_covers import root_at_minus_one
from verify_second_case_involution_descent import bernoulli_indices


ROOT = Path(__file__).resolve().parent


def rank(rows,p):
    return nmod_mat([[x % p for x in row] for row in rows],p).rank()


def weights(p,k):
    return [pow(p-1,-1,p)*pow(j,-k,p) % p for j in range(1,p)]


def geometric_rank(p,selected):
    n = p-1
    relations = [[int(i//n == t) for i in range(3*n)] for t in range(3)]
    j = list(range(1,p))
    relations += [j+j+[0]*n,j+[0]*n+[-a for a in j],[a*a for a in j]*3]
    assert rank(relations,p) == 6
    columns = []
    for k in selected:
        w = weights(p,k)
        for t in range(3):
            row = [0]*(3*n)
            row[t*n:(t+1)*n] = w
            columns.append(row)
    assert rank(columns,p) == 3*len(selected)
    quotient_rank = rank(relations+columns,p)-6
    expected = 3*len(selected)-int(p-3 in selected)
    assert quotient_rank == expected
    return {'p':p,'selected_even_characters':selected,'geometric_rank':quotient_rank,
            'geometric_relation_foundation':'Rohrlich theorem, as stated in Banerjee-Merel Theorem 29.',
            'full_geometric_kernel_proved_by_finite_matrix':False}


def descent_data(p,k,include_vectors=False):
    n = p-1
    g = int(primitive_root(p))
    gi = pow(g,-1,p)
    q = pow(g,k,p)
    w = weights(p,k)
    d = []
    for j in range(1,p):
        value = w[gi*j % p-1]-q*w[j-1]
        assert value % p == 0
        d.append(value//p)
    # Exact iteration: sigma^a(T)=T^(q^a)*product L_j^(e_j).
    exponents = [0]*n
    qpower = 1
    for _ in range(n):
        exponents = [exponents[gi*j % p-1]+qpower*d[j-1] for j in range(1,p)]
        qpower *= q
    assert (qpower-1) % p == 0
    adjustment = (qpower-1)//p
    assert all(e+adjustment*a == 0 for e,a in zip(exponents,w))
    deck = g*pow(q,-1,p) % p
    assert deck != 1 and pow(deck,n,p) == 1
    assert sum(w) % p == 0
    assert (sum(d)+q*sum(w)-sum(w)) % 2 == 0
    m = 2 if k == p-3 else 3
    N = p**m
    genus = 1+N*p*(p-3)//2
    out = {'p':p,'k':k,'g':g,'q':q,'deck_action_multiplier':deck,
           'number_of_root_equations':m,'cover_degree':N,'genus':genus,
           'integer_exponent_sigma_order_verified':n,
           'cusp_root_T0_leading_sign':(-1)**sum(w),
           'cusp_root_Tx_Ty_leading_value':1,
           'deck_fixed_subspace_dimension':0}
    if include_vectors:
        out['j_order'] = list(range(1,p))
        out['integer_w_j'] = w
        out['integer_d_j'] = d
    return out


def affine_lift_check(p,k):
    data = descent_data(p,k)
    n = p-1
    lam = data['deck_action_multiplier']
    dimension = data['number_of_root_equations']
    inverse = pow(1-lam,-1,p)
    count = 0
    for b in product(range(p),repeat=dimension):
        fixed = tuple(inverse*x % p for x in b)
        assert all((lam*x+y) % p == x for x,y in zip(fixed,b))
        value = (0,)*dimension
        total = [0]*dimension
        for _ in range(n):
            for j,x in enumerate(value):
                total[j] = (total[j]+x) % p
            value = tuple((lam*x+y) % p for x,y in zip(value,b))
        assert value == (0,)*dimension
        average = tuple(x*pow(n,-1,p) % p for x in total)
        assert average == fixed
        count += 1
    return {'p':p,'k':k,'dimension':dimension,'all_translation_vectors_checked':count,
            'unique_fixed_point_by_invertible_one_minus_lambda':True}


def local_source_check(p,m):
    previous = root_at_minus_one(p,m)
    d = previous['v_p_r_plus_one']
    r = int(previous['r_residue'])
    modulus = p**3
    phi_residue = sum((-1)**j*pow(r,p-1-j,modulus) for j in range(p)) % modulus
    assert phi_residue % p == 0
    H_residue = phi_residue//p
    assert H_residue == 1
    beta_depth = (p-1)*d-1
    reordered_depth = (p-1)*m+1
    assert beta_depth >= p+1 and reordered_depth >= p+1
    return {'p':p,'v_p_z':m,'v_p_r_plus_one':d,
            'source_Fermat_equation_verified_mod_p_exponent':previous['Fermat_equation_verified_mod_p_exponent'],
            'H_of_s_mod_p_squared':H_residue,'beta_perturbation_lambda_depth':beta_depth,
            'G_and_H_perturbation_lambda_depth':reordered_depth,
            'all_three_function_families_local_pth_powers_by_filtration':True,
            'selected_cover_has_unique_Q_p_lift_by_affine_descent':True}


def model_59():
    assert bernoulli_indices(59) == [44]
    data = descent_data(59,56,True)
    assert data['cover_degree'] == 3481 and data['genus'] == 5750613
    assert data['q'] == 15 and data['deck_action_multiplier'] == 8
    model = {
        'base_curve':'X^59+Y^59=Z^59 over Q',
        'coefficient_field':'K=Q(zeta_59)',
        'functions':{
            'F_j':'(X+zeta^j*Y)/(59*(1-zeta^j)*(X+Y))',
            'G_j':'(X-zeta^j*Z)/(X-Z)',
            'H_j':'(Y-zeta^j*Z)/(Y-Z)'},
        'equations_over_K':['T_0^59=product(F_j^w_j,j=1..58)',
                            'T_x^59=product(G_j^w_j,j=1..58)'],
        'third_equation_recovered_from_geometric_relation':True,
        'Q_model_definition':'fixed field of the explicit order-58 sigma lift below',
        'sigma_lift':{'zeta':'zeta^2','T_0':'product(F_j^d_j)*T_0^15',
                      'T_x':'product(G_j^d_j)*T_x^15','X_Y_Z':'fixed'},
        'data':data,
        'number_of_twists_required_for_this_regular_character':1,
        'rational_cusp':'unique Q point above (-1:1:0)',
        'global_non_cuspidal_point_set_computed':False,
        'expanded_Q_coefficient_plane_equations_computed':False,
        'foundations':['Rohrlich cuspidal relation theorem','Herbrand necessary direction',
                       'unramified Kummer duality','local pth-power filtration'],
    }
    (ROOT/'three_pencil_regular_cover_59.json').write_text(
        json.dumps(model,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    return data


def main():
    rank_checks,descent_checks = [],[]
    for p in (7,11,13,17,19,23,29,37,59):
        selected = list(range(2,p-1,2))
        for k in selected:
            rank_checks.append(geometric_rank(p,[k]))
            descent_checks.append(descent_data(p,k))
        rank_checks.append(geometric_rank(p,selected))
    affine = [affine_lift_check(p,k) for p in (7,11) for k in (2,p-3)]
    local = [local_source_check(p,m) for p in (7,11,37,59) for m in (2,3)]
    actual = model_59()
    fallback_indices = bernoulli_indices(16843)
    assert fallback_indices == [16840]
    fallback = {'p':16843,'irregular_indices':fallback_indices,
                'chosen_regular_character':2,'number_of_root_equations':3,
                'cover_degree':16843**3,'genus':1+16843**4*(16843-3)//2,
                'full_model_expansion_computed':False}
    dependencies = ['THREE_PENCIL_REGULAR_CHARACTER_COVERS.md','verify_three_pencil_character_covers.py',
                    'SECOND_CASE_THREE_PAIR_SPECTRA.md','RATIONAL_NORM_SATURATION_AND_LINEAR_CLASS.md',
                    'LOCAL_POWER_FILTRATION.md','verify_norm_pencil_covers.py',
                    'verify_second_case_involution_descent.py','three_pencil_regular_cover_59.json']
    report = {'geometric_character_rank_checks':rank_checks,'exact_descent_checks':descent_checks,
              'affine_unique_lift_checks':affine,'local_three_family_checks':local,
              'actual_59':actual,'actual_fallback_16843':fallback,
              'scope':'Character quotient ranks, exact Q-descent data, local source points; no global rational point computation.',
              'all_second_case_exponents_closed':False,'first_case_closed':False,'full_FLT_proved':False,
              'source_sha256':{name:sha256((ROOT/name).read_bytes()).hexdigest() for name in dependencies}}
    (ROOT/'three_pencil_character_cover_checks.json').write_text(
        json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps({'geometric_rank_checks':len(rank_checks),'exact_generator_order_checks':len(descent_checks),
                      'affine_translation_vectors':sum(x['all_translation_vectors_checked'] for x in affine),
                      'local_full_three_family_points':len(local),
                      'actual_59_degree':actual['cover_degree'],'actual_59_genus':actual['genus'],
                      'fallback_16843':fallback}))


if __name__ == '__main__':
    main()
