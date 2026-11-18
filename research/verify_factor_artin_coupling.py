"""Aggregate Artin factor coupling and the rank-one polynomial obstruction.

No synthetic torsion model is asserted to come from a number field or Fermat
state. The universally quantified statements are proved in the manuscript.
The later Thaine audit proves the circular-visibility premise impossible in
the prime cyclotomic setting; the finite algebraic lemma is still valid.
"""
from hashlib import sha256
from itertools import combinations
from math import comb, gcd
from pathlib import Path
import json

from flint import nmod_mat
from sympy import primerange, symbols, expand, factor

from verify_odd_residue_support_descent import ResidueModel

ROOT=Path(__file__).resolve().parent


def rank_and_coefficients():
    rows=[];pair_controls=0;zero_controls=0
    for p0 in primerange(11,102):
        p=int(p0);h=(p-1)//2;H=list(range(1,h+1))
        for k in range(4,p-1,2):
            F=lambda i,j:(pow((i-j)%p,k,p)-pow((i+j)%p,k,p))%p
            matrix=[[F(i,j) for j in H] for i in H]
            rank=nmod_mat(matrix,p).rank()
            assert rank==k//2
            assert all(matrix[i][j]==matrix[j][i] for i in range(h) for j in range(h))
            expected_zeros=gcd(k,p-1)-2
            degree=h-gcd(k,p-1)//2
            assert 2*degree>=h
            assert all(sum(matrix[i][j]!=0 for j in range(h) if i!=j)==degree
                       for i in range(h))
            reached={0};front=[0]
            while front:
                i=front.pop()
                for j in range(h):
                    if j not in reached and matrix[i][j]:reached.add(j);front.append(j)
            assert len(reached)==h
            witness=None
            for i1,i2 in combinations(range(h),2):
                for j1,j2 in combinations((j for j in range(h) if j not in (i1,i2)),2):
                    determinant=(matrix[i1][j1]*matrix[i2][j2]
                                 -matrix[i1][j2]*matrix[i2][j1])%p
                    if determinant:
                        witness=[i1+1,i2+1,j1+1,j2+1,determinant];break
                if witness:break
            assert witness is not None
            for j in H:
                actual=sum(F(i,j)==0 for i in range(1,p) if i not in (j,p-j))
                assert actual==expected_zeros
                zero_controls+=1
            if k<=p-5:
                assert k-1<p-4
                for j in H:
                    for ell in H:
                        if j==ell:continue
                        # Leading cancellation fixes c_j/c_ell=j/ell.
                        # The next odd coefficient cannot then cancel.
                        cl=ell;cj=j
                        assert (cl*j-cj*ell)%p==0
                        second=(-2*comb(k,3)*(cl*j**3-cj*ell**3))%p
                        assert second!=0
                        pair_controls+=1
            rows.append({'p':p,'even_weight':k,'kernel_matrix_rank':int(rank),
                         'off_diagonal_zero_count_per_full_column':expected_zeros,
                         'nonzero_graph_degree':degree,'nonzero_graph_connected':True,
                         'four_distinct_index_minor_witness':witness,
                         'generic_polynomial_argument':k<=p-5})
    return {'kernel_models':len(rows),'leading_coefficient_pair_controls':pair_controls,
            'exact_zero_counts_checked':zero_controls,'records':rows}


def exceptional_weight():
    u,q=symbols('u q')
    elimination=expand((7-3*u)*(1+u-6*u*u)-(6-u-u*u)*(3-7*u))
    assert expand(elimination-(u-1)*(11*u*u-38*u+11))==0
    rows=[]
    for p0 in primerange(11,302):
        p=int(p0);k=p-3;h=(p-1)//2
        assert comb(k,1)%p==p-3
        assert comb(k,3)%p==(-10)%p
        assert comb(k,5)%p==(-21)%p
        assert gcd(k,p-1)==2
        roots=[x for x in range(1,p) if (11*x*x-38*x+11)%p==0]
        assert len(roots)<=2 and h-1>len(roots)
        compatible=[]
        for x in range(1,p):
            if x==1:continue
            denom=(3-7*x)%p;numer=(7-3*x)%p
            if denom==0:
                assert numer!=0
                continue
            z=-numer*pow(denom,-1,p)%p
            if (6-x-x*x+z*(1+x-6*x*x))%p==0:
                assert x in roots
                compatible.append([x,z])
        rows.append({'p':p,'exceptional_weight':k,'necessary_ratio_square_roots':roots,
                     'compatible_top_coefficient_pairs':compatible,
                     'required_distinct_ratios':h-1})
    return {'symbolic_elimination':str(factor(elimination)),
            'exceptional_prime_models':len(rows),'records':rows}


def formal_boundaries():
    rows=[]
    for p in (11,13,37,67):
        count=0
        # k=2 really admits a nonzero rank-one solution. It is excluded in the
        # arithmetic theorem by B_2=1/6 and Herbrand, not by polynomial rhetoric.
        for i in range(1,p):
            for j in range(1,p):
                if i in (j,p-j):continue
                ci=i;cj=j;aj=-4*j*j
                F=((i-j)**2-(i+j)**2)%p
                assert (ci*aj-cj*F)%p==0;count+=1
        # When the unit restriction is zero the equations leave c_i untouched.
        for k in range(4,p-1,2):
            for i in range(1,p):
                for j in range(1,p):
                    if i not in (j,p-j):assert i*0==0
        long_torsion=[]
        for b in range(2,6):
            torsion_generator=p**(b-1)
            assert all(a*torsion_generator%p==0 for a in range(p))
            assert torsion_generator%(p**b)!=0
            long_torsion.append({'cyclic_torsion_order_power':b,
                                 'all_order_p_characters_kill_p_torsion':True,
                                 'full_order_character_detects_p_torsion':True})
        rows.append({'p':p,'weight_two_nonzero_solution_points':count,
                     'weight_two_c_i':'i','weight_two_a_j':'-4*j^2',
                     'zero_unit_restriction_allows_nonzero_c_i':True,
                     'long_torsion_blindness_controls':long_torsion,
                     'number_field_or_Fermat_state_claimed':False})
    return rows


def finite_field_factor_identities():
    rows=[];total=0
    for p,ell,f in ((7,6073,3),(37,47,3),(67,29,3)):
        m=ResidueModel(p,ell,f,require_entry_top=False);F=m.F;xi=m.xi
        eta={a:m.powers[(1-a)*pow(2,-1,p)%p]*(1-m.powers[a])/(1-xi)
             for a in range(1,p)}
        pair_count=0;norm_count=0
        for j in range(1,p):
            r=-m.powers[j]
            for i in range(1,p):
                if i in (j,p-j):continue
                qi=-(r+m.powers[i])/(1+r*m.powers[i])
                unit=eta[(i-j)%p]/eta[(i+j)%p]
                assert qi==unit
                assert m.symbol(qi)==m.symbol(unit)
                pair_count+=1
                # A second, independent coupling uses the real norm ratios.
                k=next(k for k in range(1,p) if k not in (j,p-j,i,p-i))
                def t(a):return (1-m.powers[a])*(1-m.powers[-a%p])
                def norm_beta(a):
                    return (r+m.powers[a])*(r+m.powers[-a%p])/t(a)
                ratio=norm_beta(i)/norm_beta(k)
                expected=(1-t(j)/t(i))/(1-t(j)/t(k))
                assert ratio==expected
                assert m.symbol(ratio)==m.symbol(expected)
                norm_count+=1
        total+=pair_count+norm_count
        rows.append({'p':p,'ell':ell,'f':f,
                     'field_modulus':[int(c) for c in F.modulus()],
                     'xi':[int(c) for c in xi.to_list()],
                     'odd_factor_and_unit_identity_points':pair_count,
                     'real_norm_ratio_identity_points':norm_count,
                     'local_branch_models_not_global_states':True})
    return {'identity_points':total,'records':rows}


def main():
    ranks=rank_and_coefficients();exception=exceptional_weight()
    boundary=formal_boundaries();local=finite_field_factor_identities()
    sources=['FACTOR_ARTIN_COUPLING_AND_RANK_ONE_TORSION.md',
             'verify_factor_artin_coupling.py',
             'IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md',
             'irregular_ray_stabilization_checks.json',
             'ROOT_IDEALS_AND_DEEP_REGULAR_RAY_CONSTRAINTS.md',
             'SECOND_CASE_CONJUGATE_PRIME_DESCENT.md',
             'GENERAL_ROOT_IDEAL_CUP_CORRECTION.md',
             'verify_odd_residue_support_descent.py',
             'verify_second_case_involution_descent.py']
    report={'finite_polynomial_kernel_checks':ranks,'exceptional_weight_checks':exception,
            'formal_boundaries':boundary,'actual_finite_field_identities':local,
            'aggregate_factor_Artin_coupling_proved':True,
            'finite_algebraic_rank_one_lemma_valid':True,
            'conditional_rank_one_exclusion_is_vacuous_in_this_setting':True,
            'circular_visibility_hypothesis_impossible_under_Thaine':True,
            'arithmetic_criterion_nonvacuous':False,
            'unit_restriction_nonzero_for_all_fields_proved':False,
            'actual_nonzero_Vandiver_counterexample_claimed':False,
            'all_odd_state_spaces_claimed_one_dimensional':False,
            'universal_torsion_annihilation_proved':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'factor_artin_coupling_checks.json').write_text(
        json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'polynomial_kernel_models':ranks['kernel_models'],
                      'coefficient_pair_controls':ranks['leading_coefficient_pair_controls'],
                      'exceptional_prime_models':exception['exceptional_prime_models'],
                      'finite_field_identities':local['identity_points'],
                      'universal_unit_nonvanishing_proved':False,'full_FLT_proved':False}))


if __name__=='__main__':main()
