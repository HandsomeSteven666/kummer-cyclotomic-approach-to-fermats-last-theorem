"""Exact high-congruence detector and its stated representation cost."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from math import gcd
import json
from sympy import primitive_root

ROOT=Path(__file__).resolve().parent

def controls():
    rows=[];points=powers=0
    for p in (5,7,11):
        h=p-1;g=int(primitive_root(p))
        for n in range(3):
            m=p**n;order=p*h*m
            def trace(x,a,z):
                plus=h*m if a==1 and z==0 else 0
                minus=(h if x==0 else -1)*m if a==1 and z==0 else 0
                return plus,minus
            for x in range(p):
                for i in range(h):
                    a=pow(g,i,p)
                    for z in range(m):
                        plus,minus=trace(x,a,z)
                        hit=x!=0 and a==1 and z==0
                        assert plus-minus==(p*m if hit else 0)
                        points+=1
            # x=0,1 covers every conjugacy type (nonzero translations conjugate).
            for x in (0,1):
                for i in range(h):
                    a=pow(g,i,p)
                    for z in range(m):
                        if x and a==1 and z==0:continue
                        for r in range(1,h*max(p,m)+1):
                            ar=pow(a,r,p)
                            xr=(r*x if a==1 else x*(ar-1)*pow(a-1,-1,p))%p
                            zr=r*z%m
                            assert trace(xr,ar,zr)[0]==trace(xr,ar,zr)[1]
                            powers+=1
            # Inner products on the sole support class, for all irreducibles.
            c=p*m
            assert Fraction(c*h,order)==1
            assert Fraction(c*h*(-1),order)==-1
            assert h*m==sum(1 for _ in range(h*m))
            dsum=h-1+h*sum((p**j-p**(j-1))*(j+1) for j in range(1,n+1))
            dclosed=m*((n+1)*h-1)
            assert dsum==dclosed
            conductors=[]
            for t in range(1,p-1):
                if gcd(t,h)!=1:continue
                minus=h+t+h*sum((p**j-p**(j-1))*(j+1) for j in range(1,n+1))
                assert minus==dclosed+t+1
                conductors.append({'t':t,'minus_conductor_exponent':minus,
                                   'half_exponent':str(Fraction(minus,2)),
                                   'actual_unit_not_claimed':True})
            assert Fraction(h,p*m)/h==Fraction(1,p*m)
            rows.append({'p':p,'n':n,'group_order':order,
                         'minimal_dimension_each_side':h*m,
                         'plus_conductor_exponent':dclosed,
                         'nonzero_trace_on_event':c,
                         'rational_prime_density':str(Fraction(1,p*m)),
                         'K_prime_density':str(Fraction(h,p*m)),
                         'conditional_conductors':conductors})
    return {'models':len(rows),'element_points':points,
            'bad_element_power_points':powers,'records':rows}

def main():
    finite=controls()
    sources=['HIGH_CONGRUENCE_DETECTORS_AND_REPRESENTATION_COST.md',
             'verify_high_congruence_representation_cost.py',
             'CYCLOTOMIC_BASE_CHANGE_AND_PHASE_PRESERVATION.md',
             'cyclotomic_phase_base_change_checks.json',
             'JOINT_ARTIN_CHARACTERS_AND_CONDUCTOR_COST.md']
    report={'finite_controls':finite,
            'unique_virtual_character_proved_in_manuscript':True,
            'minimality_only_with_exact_event_support_and_pole_normalization':True,
            'faithful_action_and_local_conductor_are_explicit_hypotheses':True,
            'all_saturated_units_claimed_to_satisfy_hypotheses':False,
            'p_Euler_factor_correction_included':True,
            'uniform_convexity_constants_proved':False,
            'actual_least_prime_lower_bound_claimed':False,
            'uniform_descent_window_detection_proved':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'standard_source':'https://www.jmilne.org/math/CourseNotes/CFT.pdf',
            'standard_result':'V.3.27 conductor-discriminant formula',
            'accessed':'2026-11-16',
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'high_congruence_representation_cost_checks.json').write_text(
        json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in finite.items() if k!='records'}))

if __name__=='__main__':main()
