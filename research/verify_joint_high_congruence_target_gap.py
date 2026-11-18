"""Joint target/unit congruence detector: exact group and cyclotomic controls."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction
import json
from sympy import primitive_root,isprime,bernoulli
from verify_second_case_sparse_dilation_seed import circular_symbols

ROOT=Path(__file__).resolve().parent

def group_controls():
    rows=[];points=powers=0
    for p in (5,7,11):
        h=p-1;g=int(primitive_root(p))
        for n in (0,1):
            m=p**n
            for target_weight in (1,3):
                lam=pow(g,target_weight,p);mu=pow(g,-1,p)
                for x in range(p):
                    for y in range(p):
                        for a in range(h):
                            for z in range(m):
                                common=a==0 and z==0
                                K=h*m if common else 0
                                Lv=p*h*m if common and x==0 else 0
                                Lu=p*h*m if common and y==0 else 0
                                Full=p*p*h*m if common and x==y==0 else 0
                                raw=p*p*K+Full-p*Lv-p*Lu
                                hit=common and x!=0 and y!=0
                                assert raw==h*p**(n+2)*int(hit)
                                points+=1
                                if hit:continue
                                # Powers through the group exponent suffice.
                                for r in range(1,h*p+1):
                                    def coord(v,mult):
                                        b=pow(mult,a,p)
                                        return (r*v if b==1 else v*(pow(b,r,p)-1)*pow(b-1,-1,p))%p
                                    xx=coord(x,lam);yy=coord(y,mu)
                                    assert not (a*r%h==0 and z*r%m==0 and xx and yy)
                                    powers+=1
                d=m*((n+1)*h-1);c=p-1
                degrees=[h*m,p*h*m,p*h*m,p*p*h*m]
                discs=[d,p*d,p*d+h*c,p*p*d+p*h*c]
                assert p*p*degrees[0]+degrees[3]-p*degrees[1]-p*degrees[2]==0
                assert p*p*discs[0]+discs[3]-p*discs[1]-p*discs[2]==0
                assert Fraction(sum(w*z for w,z in zip((p*p,p,p,1),degrees)),h)==4*p*p*m
                assert Fraction(sum(w*z for w,z in zip((p*p,p,p,1),discs)),h)==Fraction(4*p*p*d,h)+2*p*c
                rows.append({'p':p,'n':n,'target_weight':target_weight,
                             'degrees':degrees,'discriminant_exponents':discs,
                             'joint_density':str(Fraction(h,p**(n+2))),
                             'net_zero_count_main_term':0,
                             'group_models_not_all_asserted_actual_fields':True})
    return {'models':len(rows),'element_points':points,'bad_power_points':powers,'records':rows}

def actual_symbols():
    p=67
    assert int(bernoulli(58).p)%p==0 and int(bernoulli(2).p)%p!=0
    def evaluate(ell):
        assert isprime(ell) and (ell-1)%p==0
        xi=pow(int(primitive_root(ell)),(ell-1)//p,ell)
        digits=[z[1] for z in circular_symbols(p,ell,xi,(8,64))]
        for k,digit in zip((58,2),digits):
            full=1
            for a in range(1,p):
                eta=pow(xi,(1-a)*pow(2,-1,p)%p,ell)*(1-pow(xi,a,ell))*pow(1-xi,-1,ell)%ell
                full=full*pow(eta,pow(a,-k,p),ell)%ell
            assert pow(full,(ell-1)//p,ell)==pow(xi,2*digit%p,ell)
        return xi,digits
    rows=[]
    for n,expected in ((0,269),(1,17957)):
        checked=0
        for a in range(2,2*(expected//p**(n+1)+1),2):
            ell=a*p**(n+1)+1
            if not isprime(ell):continue
            xi,digits=evaluate(ell);checked+=1
            if all(digits):break
        assert ell==expected
        rows.append({'n':n,'ell':ell,'xi':xi,'target_and_unit_digits':digits,
                     'all_smaller_candidates_checked':checked})
    xi,miss=evaluate(57487)
    assert miss==[0,53]
    assert rows[0]['target_and_unit_digits']==[40,55]
    assert rows[1]['target_and_unit_digits']==[39,58]
    return {'p':p,'target_weight':58,'unit_weight':2,
            'least_joint_detecting_primes':rows,
            'actual_missed_target':{'ell':57487,'xi':xi,'target_and_unit_digits':miss},
            'full_orbit_unit_symbol_independently_checked':True,
            'Vandiver_counterexample_claimed':False,'Fermat_state_claimed':False}

def main():
    groups=group_controls();actual=actual_symbols()
    sources=['JOINT_HIGH_CONGRUENCE_QUOTIENT_AND_TARGET_GAP.md',
             'verify_joint_high_congruence_target_gap.py',
             'POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md',
             'WEIGHTED_DIVISOR_IDENTITY_AND_DETECTION.md',
             'ABSOLUTE_SPECTRAL_BOUNDS_AND_SATURATION_WINDOW.md',
             'AUXILIARY_CHARACTER_COVERAGE.md',
             'verify_second_case_sparse_dilation_seed.py']
    data={'group_and_field_invariant_controls':groups,'actual_cyclotomic_controls':actual,
          'joint_weighted_identity_proved_in_manuscript':True,
          'single_unit_detector_claimed_to_imply_target_detection':False,
          'single_unit_linear_pole_excess_transferred_to_joint_quotient':False,
          'uniform_joint_spectral_margin_proved':False,
          'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
          'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'joint_high_congruence_target_gap_checks.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'group_models':groups['models'],'element_points':groups['element_points'],
                      'bad_power_points':groups['bad_power_points'],
                      'actual_joint_primes':[r['ell'] for r in actual['least_joint_detecting_primes']],
                      'actual_missed_target_prime':57487,'full_FLT_proved':False}))

if __name__=='__main__':main()
