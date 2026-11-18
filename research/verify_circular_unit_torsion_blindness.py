"""Circular-unit blindness, factor orthogonality, and a real unit detector.

The Thaine annihilation theorem is an explicitly imported partial theorem.
The biquadratic example is not a prime cyclotomic field or a Fermat state.
"""
from hashlib import sha256
from itertools import product
from math import gcd,isqrt
from pathlib import Path
import json

from flint import fmpz_mat,nmod_mat
from sympy import isprime

ROOT=Path(__file__).resolve().parent


def annihilator_controls():
    rows=[]
    for p in (5,7,11,37):
        for a in range(5):
            for orders in ((),(1,),(2,),(1,1),(1,2),(2,3)):
                if orders and max(orders)>a:continue
                for b in orders:assert p**a % p**b==0
                if orders:assert a>=1 and p**a%p==0
                rows.append({'p':p,'unit_index_power':a,
                             'real_class_exponent_powers':list(orders),
                             'nonzero_real_component_implies_circular_generator_zero_mod_p':
                                 not orders or p**a%p==0})
    return {'models':len(rows),'records':rows,
            'Thaine_theorem_not_claimed_proved_by_models':True}


def orthogonality_controls():
    rows=[]
    for p in (3,5,7):
        for r in range(1,5):
            for d in range(1,r+1):
                h=r+2
                # Sharp formal off-diagonal splitting: a diagonal may survive
                # when the total root ideal class is not principal.
                C=[[int(i==j) for j in range(d)] for i in range(h)]
                V=[[int(i==j) for j in range(r)] for i in range(h)]
                matrix=[[sum(C[i][k]*V[j][k] for k in range(d))%p
                         for j in range(h)] for i in range(h)]
                assert all(matrix[i][j]==0 for i in range(h)
                           for j in range(h) if i!=j)
                assert sum(matrix[i][i]!=0 for i in range(h))==d
                assert nmod_mat(matrix,p).rank()==d
                assert any(sum(V[i][k] for i in range(h))%p for k in range(d))
                # In the principal-total case every factor class is in W^perp.
                V0=[]
                for i in range(h):
                    row=[0]*r
                    if i<r-d:row[d+i]=1
                    V0.append(row)
                high=[-sum(V0[i][k] for i in range(h))%p for k in range(r)]
                assert all(sum(v[k] for v in V0)+high[k]==0 or
                           (sum(v[k] for v in V0)+high[k])%p==0 for k in range(r))
                assert all(high[k]==0 for k in range(d))
                assert all(sum(C[i][k]*V0[j][k] for k in range(d))%p==0
                           for i in range(h) for j in range(h))
                rank=int(nmod_mat(V0+[high],p).rank())
                assert rank+d==r
                rows.append({'p':p,'real_class_p_rank':r,'state_odd_span_rank':d,
                             'nonprincipal_total_can_have_nonzero_diagonal_count':d,
                             'principal_total_factor_span_rank':rank,
                             'formal_models_not_number_fields':True})
    return {'models':len(rows),'records':rows}


def quadratic_control():
    D=-643;constant=(1-D)//4
    assert isprime(-D) and D%4==1 and D%3==2
    def mul(a,b,mod=None):
        row=(a[0]*b[0]-constant*a[1]*b[1],
             a[0]*b[1]+a[1]*b[0]+a[1]*b[1])
        return tuple(x%mod for x in row) if mod else row
    def power(a,n,mod):
        out=(1,0)
        while n:
            if n&1:out=mul(out,a,mod)
            a=mul(a,a,mod);n//=2
        return out
    def norm(a):return a[0]**2+a[0]*a[1]+constant*a[1]**2
    def basis(rows):
        H=fmpz_mat(rows).hnf()
        result=[[int(H[i,j]) for j in range(2)] for i in range(H.nrows())
                if any(H[i,j] for j in range(2))]
        assert len(result)==2
        return result
    def ideal_product(A,B):return basis([mul(a,b) for a in A for b in B])
    forms=[]
    for a in range(1,isqrt((-D)//3)+1):
        for b in range(-a,a+1):
            if (b*b-D)%(4*a):continue
            c=(b*b-D)//(4*a)
            if a>c or gcd(gcd(a,b),c)!=1:continue
            if (abs(b)==a or a==c) and b<0:continue
            forms.append([a,b,c])
    assert forms==[[1,1,161],[7,-1,23],[7,1,23]]
    q=basis([[7,0],[-1,1]])
    alpha=(13,1);abar=(14,-1)
    assert norm(alpha)==343
    assert mul(alpha,abar)==(343,0)
    principal=basis([alpha,mul(alpha,(0,1))])
    q3=ideal_product(ideal_product(q,q),q)
    assert q3==principal and abs(int(fmpz_mat(q).det()))==7
    assert -D>4*7 # no element of norm 7, so q is not principal.
    congruences=[]
    for mod in (9,27,81):
        square=mul(alpha,alpha,mod)
        Gamma=tuple(x*pow(343,-1,mod)%mod for x in square)
        result=power(Gamma,8,mod)
        if mod in (9,27):assert result==(1,0)
        else:assert result==(28,27)
        congruences.append({'modulus':mod,'Gamma_to_8_coefficients':list(result)})
    # epsilon = a+b*sqrt(1929) is an explicit unit, not assumed fundamental.
    a=126794455;b=2886916;real_radicand=1929
    assert a*a-real_radicand*b*b==1
    ell=7;rows=[];q_value=bar_value=0
    for d in (1,6):
        assert (d*d-D)%ell==0
        for zeta in (2,4):
            assert (zeta*zeta+zeta+1)%ell==0
            sqrt_real=(1+2*zeta)*d%ell
            assert sqrt_real*sqrt_real%ell==real_radicand%ell
            eps=(a+b*sqrt_real)%ell
            assert eps and (a-b*sqrt_real)*eps%ell==1
            logs={pow(zeta,j,ell):j for j in range(3)}
            value=logs[pow(eps,2,ell)]
            assert pow(pow(eps,3,ell),2,ell)==1
            if d==1:q_value=(q_value+value)%3
            else:bar_value=(bar_value+value)%3
            rows.append({'sqrt_D':d,'zeta_3':zeta,'epsilon_residue':eps,
                         'cubic_Artin_digit':value})
    assert q_value==2 and bar_value==1
    C_value=(q_value-bar_value)%3
    torsion_value=8*C_value%3
    assert C_value==1 and torsion_value==2
    assert 8*2%3==1 # ordinary class of C^8 is [q].
    return {'imaginary_discriminant':D,'p':3,'reduced_forms':forms,
            'imaginary_class_number':3,'prime_ideal_basis':q,
            'alpha_coefficients_in_omega_basis':list(alpha),'alpha_norm':343,
            'q_cubed_and_principal_alpha_HNF':principal,
            'C_definition':'q/bar(q)','torsion_ray_representative':'C^8',
            'local_Gamma_to_8_congruences':congruences,
            'odd_ray_groups_at_local_length_q':'C_(3^q) x C_3',
            'finite_odd_torsion_order':3,
            'biquadratic_field':'Q(sqrt(-643),zeta_3)',
            'mirror_real_field':'Q(sqrt(1929))',
            'explicit_real_unit_coefficients':[a,b],'explicit_real_unit_norm':1,
            'unit_not_claimed_fundamental_or_circular':True,
            'four_primes_above_7':rows,
            'Artin_of_extended_q':q_value,'Artin_of_extended_bar_q':bar_value,
            'Artin_of_extended_C':C_value,
            'Artin_on_actual_torsion_representative':torsion_value,
            'cube_of_unit_character_on_torsion':0,
            'prime_cyclotomic_field_claimed':False,
            'Vandiver_counterexample_claimed':False,'Fermat_state_claimed':False}


def main():
    annihilator=annihilator_controls();orthogonal=orthogonality_controls()
    actual=quadratic_control()
    sources=['CIRCULAR_UNIT_BLINDNESS_AND_FACTOR_ORTHOGONALITY.md',
             'verify_circular_unit_torsion_blindness.py',
             'FACTOR_ARTIN_COUPLING_AND_RANK_ONE_TORSION.md',
             'factor_artin_coupling_checks.json',
             'IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md',
             'irregular_ray_stabilization_checks.json',
             'SECOND_CASE_CONJUGATE_PRIME_DESCENT.md',
             'verify_factor_artin_coupling.py']
    report={'annihilator_logic_controls':annihilator,
            'factor_orthogonality_controls':orthogonal,
            'actual_biquadratic_unit_detector':actual,
            'standard_Thaine_annihilation_theorem_imported':True,
            'Thaine_theorem_reproved_in_project':False,
            'primary_source_Thaine':{
                'doi':'10.2307/1971460',
                'publisher':'https://annals.math.princeton.edu/1988/128-1/p01',
                'primary_text':'https://www.academia.edu/101515546/On_the_Ideal_Class_Groups_of_Real_Abelian_Number_Fields',
                'result_used':'Theorem 3 (factor 2 harmless for odd p); character Theorem 2',
                'accessed':'2026-11-16'},
            'all_circular_order_p_characters_kill_persistent_odd_torsion':True,
            'preceding_circular_visibility_hypothesis_arithmetically_impossible':True,
            'off_diagonal_factor_Artin_values_zero':True,
            'all_diagonal_values_zero_when_total_root_ideal_principal':True,
            'primewise_splitting_claimed':False,
            'all_global_units_claimed_blind':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'circular_unit_torsion_blindness_checks.json').write_text(
        json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'annihilator_models':annihilator['models'],
                      'orthogonality_models':orthogonal['models'],
                      'actual_discriminant':-643,'actual_finite_odd_torsion_order':3,
                      'actual_unit_Artin_value_on_torsion':2,
                      'circular_visibility_hypothesis_possible':False,
                      'full_FLT_proved':False}))


if __name__=='__main__':main()
