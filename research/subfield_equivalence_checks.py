"""Finite abstract checks of equivalence and averaging; no actual Fermat class."""
from math import gcd
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parent

# Free unit lattice: 2 delta = p q. Explicit p-root and all square gauges.
exponent_checks=0
for p in (5,7,11,13):
    a=(p+1)//2
    for delta in range(-80,81):
        if 2*delta % p:
            continue
        q=2*delta//p
        theta=a*q-delta
        assert p*theta==delta and 2*theta==q
        for unit_exp in (-7,-1,0,2,9):
            assert 2*(delta+p*unit_exp)==p*(q+2*unit_exp)
            exponent_checks+=1


def primitive_root_mod(p, r):
    mod=p**r
    size=(p-1)*p**(r-1)
    prime_divisors=[]
    n=size
    for q in range(2,size+1):
        if n%q==0:
            prime_divisors.append(q)
            while n%q==0:
                n//=q
        if n==1:
            break
    return next(g for g in range(2,mod)
                if gcd(g,p)==1 and all(pow(g,size//q,mod)!=1 for q in prime_divisors))


averaging_checks=0
profiles=[]
for p,d in [(5,2),(7,3),(13,3),(17,2)]:
    for r in range(1,5):
        mod=p**r
        generator=primitive_root_mod(p,r)
        rho=pow(generator,((p-1)*p**(r-1))//d,mod)
        assert pow(rho,d,mod)==1 and all(pow(rho,j,mod)!=1 for j in range(1,d))
        # Three-character local power quotient. First is D-fixed; others nonfixed.
        weights=[1,rho,pow(rho,d-1,mod)]
        c=pow(d,-1,mod)
        e=(-pow(2,-1,mod))%mod
        norm_weights=[sum(pow(weight,j,mod) for j in range(d))%mod for weight in weights]
        assert norm_weights==[d,0,0]
        for b in (0,1,2,p-1,p,p+1,mod-1):
            B=[b%mod,0,0]
            for noise in [(0,0,0),(1,2,3),(-3,4,-5)]:
                # A lifted unit which restores B modulo p^r.
                unit=[-B[i]+mod*noise[i] for i in range(3)]
                averaged=[c*norm_weights[i]*unit[i] for i in range(3)]
                w=[e*x for x in averaged]
                assert all((averaged[i]+B[i])%mod==0 for i in range(3))
                assert all((-2*w[i]+B[i])%mod==0 for i in range(3))
                assert all((weights[i]*w[i]-w[i])%mod==0 for i in range(3))
                averaging_checks+=1
        profiles.append(dict(p=p,subgroup_order=d,root_layer=r,
                             norm_weights=norm_weights,averaging_exponent=c,
                             square_exponent=e,
                             scope='Synthetic character module, not actual global unit image'))

# Multiplicative state scaling exponents: coefficient changes by u^p if Xi fixed.
state_checks=0
for p in (5,7,13):
    for w_exp in range(-9,10):
        u_exp=-2*w_exp
        assert p*u_exp == -2*p*w_exp
        # epsilon_D -> epsilon_D w^p; U -> U w^-2 leaves epsilon_D^2 U^p unchanged.
        assert 2*p*w_exp+p*(-2*w_exp)==0
        state_checks+=1

names=['SUBFIELD_EQUIVALENCE_AND_RESTORATION.md','subfield_equivalence_checks.py',
       'STABILIZER_SUBFIELD_NORMAL_FORM.md','INTEGER_START_ALL_LAYER_RESTORATION.md',
       'SUBFIELD_CONSTRAINT_SCOPE_AUDIT.md','LOCAL_POWER_FILTRATION.md']
report=dict(scope='Abstract unit-exponent and local-power quotient arithmetic only; no actual Fermat class',
            exponent_checks=exponent_checks,averaging_checks=averaging_checks,
            state_checks=state_checks,profiles=profiles,
            next_collision_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'subfield_equivalence_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(exponent_checks=exponent_checks,averaging_checks=averaging_checks,
                      state_scaling_checks=state_checks,next_collision_proved=False)))
