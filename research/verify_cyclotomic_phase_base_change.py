"""Cyclotomic residue extension and preservation of saturated-unit symbols."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
from sympy import isprime, n_order, primitive_root

ROOT=Path(__file__).resolve().parent

def vp(n,p):
    a=0
    while n%p==0:n//=p;a+=1
    return a

def local_controls():
    rows=[];points=0
    for p in (3,5,7,11):
        for a in (1,2,3):
            Q=next(k*p**a+1 for k in range(1,200) if k%p and isprime(k*p**a+1))
            N=Q-1;g=int(primitive_root(Q));z=pow(g,N//p,Q)
            for n in range(4):
                f=p**max(0,n+1-a);mod=p**(n+1)
                assert int(n_order(Q,mod))==f
                upper=pow(Q,f)-1
                assert vp(upper,p)==max(a,n+1)
                for x in range(N):
                    eps=pow(g,x,Q)
                    low=pow(eps,N//p,Q)
                    high=pow(eps,upper//p,Q)
                    assert low==pow(z,x%p,Q) and high==pow(low,f,Q)
                    if n>=1:
                        c=pow(eps,p**n,Q)
                        assert pow(c,upper//p**(n+1),Q)==high
                        if a<=n:assert high==1
                    points+=1
                rows.append({'p':p,'Q':Q,'a':a,'n':n,'residue_degree':f,
                             'upper_norm_minus_one_valuation':vp(upper,p),
                             'order_p_symbols_preserved':f==1})
    return {'models':len(rows),'element_points':points,'records':rows}

def actual_field():
    def mul(x,y):
        c=[0]*5
        for i in range(3):
            for j in range(3):c[i+j]+=x[i]*y[j]
        for i in (4,3):c[i-3]+=3*c[i]
        return tuple(t%7 for t in c[:3])
    def power(x,n):
        out=(1,0,0)
        while n:
            if n&1:out=mul(out,x)
            x=mul(x,x);n//=2
        return out
    assert all(pow(x,3,7)!=3 for x in range(7))
    u=(0,1,0);r=power(u,2)
    assert power(u,3)==(3,0,0) and power(u,6)==(2,0,0)
    assert power(r,9)==(1,0,0) and power(r,3)!=(1,0,0)
    assert power(u,7)==(0,2,0) and power(u,343)==u
    count=0
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                x=(x0,x1,x2)
                assert power(x,343)==x
                if x!=(0,0,0):assert power(x,342)==(1,0,0)
                count+=1
    assert pow(3,2,7)==2 and pow(6,38,7)==1
    detector=json.loads((ROOT/'circular_unit_torsion_blindness_checks.json').read_text(encoding='utf-8'))
    actual=detector['actual_biquadratic_unit_detector']['four_primes_above_7'][0]
    assert actual['epsilon_residue']==3 and actual['cubic_Artin_digit']==1
    return {'p':3,'Q':7,'field_modulus_coefficients':[4,0,0,1],
            'all_field_elements_checked':count,'u_cubed':[3,0,0],
            'u_to_7':[0,2,0],'u_to_343':[0,1,0],
            'mu_9_generator_u_squared':list(r),'lower_symbol_digit':1,
            'upper_symbol_digit':0,'higher_recovery_of_cube':1,
            'Fermat_state_claimed':False}

def group_controls():
    rows=[]
    for p in (3,5,7,11):
        for n in range(1,4):
            # Abstract product is the group after the proven disjointness.
            order=p**(n+1)
            assert Fraction(p-1,order)==sum((Fraction(1,order) for b in range(1,p)),Fraction())
            for cyc in range(p**n):
                # If a residue-degree multiple p is used, all p detector
                # coordinates have the same restriction after powering.
                images={(p*b%p,p*cyc%(p**n)) for b in range(p)}
                assert len(images)==1
            rows.append({'p':p,'n':n,'product_group_order':order,
                         'fixed_nonzero_digit_and_cyclotomic_identity_density':str(Fraction(1,order)),
                         'all_nonzero_digits_density':str(Fraction(p-1,order)),
                         'lost_digit_fiber_size':p})
    return {'models':len(rows),'records':rows,'Chebotarev_not_proved_by_enumeration':True}

def main():
    local=local_controls();actual=actual_field();groups=group_controls()
    sources=['CYCLOTOMIC_BASE_CHANGE_AND_PHASE_PRESERVATION.md',
             'verify_cyclotomic_phase_base_change.py',
             'SATURATED_UNITS_AND_RESIDUE_PHASE_THRESHOLD.md',
             'saturated_unit_phase_threshold_checks.json',
             'circular_unit_torsion_blindness_checks.json',
             'FIRST_CASE_HIGHER_ARTIN_CORRECTION.md',
             'SECOND_CASE_CONJUGATE_PRIME_DESCENT.md']
    report={'local_base_change_controls':local,'actual_finite_field':actual,
            'product_group_controls':groups,
            'local_degree_and_symbol_formulas_proved_in_manuscript':True,
            'nontrivial_character_disjointness_proved_in_manuscript':True,
            'standard_Chebotarev_imported':True,
            'standard_sources':['https://kskedlaya.org/cft/sec_Kummer_theory.html',
                                'https://www.jmilne.org/math/CourseNotes/CFT.pdf'],
            'accessed':'2026-11-16',
            'bad_support_base_change_recovers_original_symbol':False,
            'uniform_small_detecting_prime_proved':False,
            'auxiliary_primes_automatically_in_Fermat_support':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'cyclotomic_phase_base_change_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'local_models':local['models'],'element_points':local['element_points'],
                      'actual_extension_field_size':343,'product_group_models':groups['models'],
                      'uniform_small_detecting_prime_proved':False,'full_FLT_proved':False}))

if __name__=='__main__':main()
