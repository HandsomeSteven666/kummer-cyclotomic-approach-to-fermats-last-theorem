"""Weighted divisor identity: exact prime-side controls, no zero locations."""
from hashlib import sha256
from pathlib import Path
import json
import sympy as sp
from flint import arb,acb,ctx,nmod_poly

ROOT=Path(__file__).resolve().parent
ctx.prec=128
x=sp.symbols('x');f=x**5+5*x**3+5*x-1

def phi(R,z):
    return 2*((R*z).cosh()-1)/(R*z*z)

def tail_bound(n,R,U):
    p=5;h=4;m=p**n;c=4;d=m*((n+1)*h-1);e=(d-h+1)//h
    S=2*p*m;L=(2*d+2*e+c)*arb(p).log();U=arb(U)
    C=2*((R/2).cosh()+1)/R
    return C*(2*(L+S*(U.log()+1))/(arb.pi()*U)
              +(arb('0.228')*(L+S*(U.log()+arb('0.5')))
                +arb('23.108')*S+arb('13.560'))/U**2)

def actual_controls():
    first={};rows=[];degree_checks=0;tested=0
    for ell0 in sp.primerange(2,11252):
        ell=int(ell0)
        if ell%5!=1:continue
        irreducible=bool(sp.Poly(f,x,modulus=ell).is_irreducible)
        roots=sp.sqrt_mod(5,ell,all_roots=True)
        assert len(roots)==2
        residues=[((1+int(r))*pow(2,-1,ell))%ell for r in roots]
        detected=[pow(e,(ell-1)//5,ell)!=1 for e in residues]
        assert detected[0]==detected[1]==irreducible
        tested+=1
        for n in range(4):
            if n not in first and (ell-1)%5**(n+1)==0 and irreducible:first[n]=ell
    assert first=={0:11,1:101,2:251,3:11251}
    for n,ell in first.items():
        X=ell+1;R=arb(X).log();M=5**(n+1)
        P=arb(0);r=1
        while 5**r<X:
            P+=arb(5).log()/arb(5**r).sqrt()*(1-r*arb(5).log()/R);r+=1
        D=M*arb(ell).log()/arb(ell).sqrt()*(1-arb(ell).log()/R)
        assert D>0
        threshold=4*arb(5).log()-2*phi(R,arb('0.5'))+2*P
        A=threshold+2*D
        assert A>threshold
        U=10
        while not tail_bound(n,R,U)<D/2:U*=10
        rows.append({'n':n,'modulus':M,'least_good_prime':ell,'X':X,
                     'threshold_ball':str(threshold),'twice_detection_sum_ball':str(2*D),
                     'finite_height_tail_budget':U,'tail_upper_bound_ball':str(tail_bound(n,R,U)),
                     'zeros_below_this_height_not_certified':True,
                     'spectral_sum_inferred_by_proved_identity_ball':str(A)})
    for ell0 in sp.primerange(2,102):
        ell=int(ell0)
        if ell==5:continue
        fac=nmod_poly([-1,5,0,5,0,1],ell).factor()[1]
        assert all(mult==1 for factor,mult in fac)
        degrees=[factor.degree() for factor,mult in fac]
        order=int(sp.n_order(ell,5))
        for r in range(1,7):
            value=(4 if r%order==0 else 0)+1-sum(d for d in degrees if r%d==0)
            good=ell%5==1 and degrees==[5]
            assert value==(5 if good and r%5 else 0)
            degree_checks+=1
    return {'tested_split_rational_primes':tested,'first_prime_records':rows,
            'three_field_prime_power_coefficient_checks':degree_checks,
            'spectral_sum_not_independently_computed_from_zeros':True}

def sign_controls():
    rows=[]
    for rr in (1,2,4,8,16,32):
        R=arb(rr);delta=1/arb(rr+4);gamma=2*arb.pi()/R
        assert gamma>delta
        value=phi(R,acb(delta,gamma)).real
        explicit=2*((R*delta).cosh()-1)/R*(delta**2-gamma**2)/(delta**2+gamma**2)**2
        assert value.overlaps(explicit) and value<0
        rows.append({'R':rr,'delta':str(delta),'height':str(gamma),
                     'quartet_weight_ball':str(4*value),
                     'unweighted_pole_count_increment':4})
    return {'records':rows,'formal_divisors_only':True,
            'actual_L_function_divisor_modification_claimed':False}

def main():
    U,L,S=sp.symbols('U L S',positive=True)
    a=sp.Rational(228,1000);b=sp.Rational(23108,1000);c=sp.Rational(13560,1000)
    N=U*(L+S*sp.log(U))/sp.pi+a*(L+S*sp.log(U))+b*S+c
    J=2*(L+S*(sp.log(U)+1))/(sp.pi*U)+(a*(L+S*(sp.log(U)+sp.Rational(1,2)))+b*S+c)/U**2
    assert sp.simplify(sp.diff(J,U)+2*N/U**3)==0
    actual=actual_controls();sign=sign_controls()
    sources=['WEIGHTED_DIVISOR_IDENTITY_AND_DETECTION.md',
             'verify_weighted_divisor_detection.py',
             'DEGREE_ZERO_QUOTIENT_AND_COMPULSORY_POLES.md',
             'degree_zero_compulsory_pole_checks.json',
             'HIGH_CONGRUENCE_DETECTORS_AND_REPRESENTATION_COST.md']
    data={'actual_quintic_prime_side_controls':actual,'formal_sign_controls':sign,
          'weighted_identity_and_detection_equivalence_proved_in_manuscript':True,
          'unweighted_pole_count_alone_claimed_sufficient':False,
          'uniform_weighted_spectral_margin_proved':False,
          'explicit_finite_height_tail_bound_proved_in_manuscript':True,
          'tail_primitive_symbolically_differentiated':True,
          'independent_zero_locations_computed':False,
          'joint_unramified_target_detection_proved':False,
          'new_exponent_coverage_claimed':False,'full_FLT_proved':False,
          'source_sha256':{s:sha256((ROOT/s).read_bytes()).hexdigest() for s in sources}}
    (ROOT/'weighted_divisor_detection_checks.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'split_primes_tested':actual['tested_split_rational_primes'],
                      'prime_power_checks':actual['three_field_prime_power_coefficient_checks'],
                      'actual_first_primes':[r['least_good_prime'] for r in actual['first_prime_records']],
                      'negative_weight_quartets':len(sign['records']),'full_FLT_proved':False}))

if __name__=='__main__':main()
