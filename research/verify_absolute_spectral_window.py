"""Conditional absolute spectral bounds; no GRH or band theorem proved."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction
import json
from flint import arb,ctx
ctx.prec=128
ROOT=Path(__file__).resolve().parent

def margin(p,n,c,theta,R):
    h=p-1;m=p**n;d=m*((n+1)*h-1);e=(d-h+1)//h
    S=2*p*m;L=(2*d+2*e+c)*arb(p).log()
    K=(1/arb.pi()+arb('0.228'))*L+arb('23.108')*S+arb('13.560')
    J=2*(L+S)/arb.pi()+arb('0.228')*(L+arb(S)/2)+arb('23.108')*S+arb('13.560')
    R=arb(R);delta=arb(theta.numerator)/theta.denominator-arb('0.5')
    B=R*(delta*R).exp()*K+2*((delta*R).cosh()+1)/R*J
    left=16*((R/2).cosh()-1)/R
    right=c*arb(p).log()+2*arb(p).log()/(arb(p).sqrt()-1)+B
    return left-right,B/left

def main():
    rows=[];exponents=[]
    for theta in (Fraction(1,2),Fraction(3,5),Fraction(2,3),Fraction(31,32)):
        for n in (0,1,2):
            a=Fraction(n+1,1)/(1-theta);b=Fraction(3,1)/(1-theta)
            assert (a<3)==(theta<1-Fraction(n+1,3))
            if n>=1:assert a>=4
            exponents.append({'theta':str(theta),'n':n,'p_exponent':str(a),
                              'log_exponent':str(b),'strictly_below_cubic_in_this_bound':a<3})
    for p in (5,37,67,101,1009):
        for n in (0,1):
            for theta in (Fraction(1,2),Fraction(3,5),Fraction(31,32)):
                R=2
                while not margin(p,n,p-1,theta,R)[0]>0:R+=1
                value,ratio=margin(p,n,p-1,theta,R)
                assert value>0
                rows.append({'p':p,'n':n,'theta_assumed':str(theta),'R':R,
                             'sufficient_inequality_margin_ball':str(value),
                             'conditional_prime_upper_bound_ball':str(arb(R).exp()),
                             'actual_zeros_or_GRH_not_certified':True})
    ratios=[]
    for p in (101,1009,10007):
        for n in (0,1,2):
            _,ratio=margin(p,n,p-1,Fraction(1,2),3*arb(p).log())
            scale=arb(p)**n/arb(p).sqrt()*arb(p).log()**3
            assert ratio>0
            ratios.append({'p':p,'n':n,'absolute_budget_over_main_ball':str(ratio),
                           'ratio_over_predicted_scale_ball':str(ratio/scale)})
    sources=['ABSOLUTE_SPECTRAL_BOUNDS_AND_SATURATION_WINDOW.md',
             'verify_absolute_spectral_window.py',
             'WEIGHTED_DIVISOR_IDENTITY_AND_DETECTION.md',
             'weighted_divisor_detection_checks.json',
             'DEGREE_ZERO_QUOTIENT_AND_COMPULSORY_POLES.md',
             'SATURATED_UNITS_AND_RESIDUE_PHASE_THRESHOLD.md']
    report={'conditional_interval_models':rows,'asymptotic_exponent_controls':exponents,
            'cubic_window_budget_ratios':ratios,
            'conditional_spectral_estimate_proved_in_manuscript':True,
            'GRH_proved':False,'uniform_band_assumption_proved_here':False,
            'signed_spectral_saving_proved':False,
            'new_2026_papers_imported_from_abstracts':False,
            'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
            'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'absolute_spectral_window_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'conditional_interval_models':len(rows),'exponent_controls':len(exponents),
                      'cubic_budget_models':len(ratios),'GRH_proved':False,'full_FLT_proved':False}))

if __name__=='__main__':main()
