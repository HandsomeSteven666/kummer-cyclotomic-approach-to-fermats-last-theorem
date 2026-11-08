"""Finite checks of the conditional sign-swap descent, not an actual Fermat state."""
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import hashlib
import json
from stabilizer_subfield_checks import Cyclotomic

ROOT=Path(__file__).resolve().parent
ring_cases=[]
factor_checks=0
for p in (5,13,17,37):
    a=next(x for x in range(2,p) if x*x%p==p-1)
    C=Cyclotomic(p)
    z=C.reduce([0,1])
    kappa=C.sub(C.scale(C.one,2),C.add(z,C.sigma(z,p-1)))
    R=C.sub(C.scale(C.one,5),kappa)
    A=C.scale(R,-1)
    B=C.sigma(R,a)
    assert C.sigma(A,a)==C.scale(B,-1)
    assert C.sigma(B,a)==C.scale(A,-1)
    tau=(-a)%p
    root=C.add(C.eta(2),z)
    assert C.sigma(C.sigma(root,tau),tau)==C.sigma(root,p-1)
    U=C.mul(root,C.sigma(root,p-1))
    twisted=C.sigma(root,tau)
    Ua=C.mul(twisted,C.sigma(twisted,p-1))
    assert Ua==C.sigma(U,a)
    assert C.sigma(C.scale(U,-1),a)==C.scale(Ua,-1)
    assert C.sigma(Ua,a)==U
    for j in range(1,p):
        zj=C.power(z,j)
        zaj=C.power(z,a*j%p)
        num=C.add(A,C.mul(zj,B))
        den=C.sub(C.one,zj)
        numa=C.add(A,C.mul(zaj,B))
        dena=C.sub(C.one,zaj)
        # hat_sigma(beta_j) = conjugate(beta_aj), without dividing ring elements.
        assert C.mul(C.sigma(num,a),C.sigma(dena,p-1))==C.mul(C.sigma(numa,p-1),C.sigma(den,a))
        assert C.mul(C.sigma(num,tau),dena)==C.mul(numa,C.sigma(den,tau))
        assert a*j%p not in (j,(-j)%p)
        factor_checks+=1
    # Real unit symmetrization with an explicit known invariant class.
    eta=C.eta(3)
    fixed=C.mul(C.eta(2),C.sigma(C.eta(2),a))
    epsilon=C.mul(fixed,C.power(eta,p))
    norm_e=C.mul(epsilon,C.sigma(epsilon,a))
    c=(p+1)//2
    e_star=C.power(norm_e,c)
    assert C.sigma(e_star,a)==e_star
    norm_eta=C.mul(eta,C.sigma(eta,a))
    theta_num=C.mul(fixed,C.power(norm_eta,c))
    # e_star/epsilon = (fixed * norm_eta^c / eta)^p.
    assert C.mul(e_star,C.power(eta,p))==C.mul(epsilon,C.power(theta_num,p))
    ring_cases.append(dict(p=p,a=a,tau_exponent=tau,nonzero_indices=p-1,
                           unit_symmetrization=True,twisted_lift_square='complex conjugation',
                           scope='Ordinary exact ring elements; not a historical state'))

module_checks=0
support_checks=0
for p in (5,7,13):
    for v in product(range(p),repeat=3):
        sv=(v[0],v[1],(-v[2])%p)
        diff=tuple((a-b)%p for a,b in zip(sv,v))
        # V = plus eigenspace: if the pair difference lies in V, it must vanish.
        if diff[2]==0:
            assert sv==v
        assert (diff[0],diff[1],(-diff[2])%p)==tuple((-x)%p for x in diff)
        module_checks+=1
        # Larger V includes a minus direction, detected only on the support.
        # The plus directions remain undetected: this is not whole-V separation.
        detects_minus=diff[2]
        if detects_minus==0:
            assert diff==(0,0,0)
        support_checks+=1
negative=dict(p=7,C=(0,1),sigma_C=(0,6),
              scope='Nonzero minus-direction model; no actual deep field asserted')
assert negative['C']!=negative['sigma_C']
assert ((negative['sigma_C'][1]-negative['C'][1])%7)!=0

B=[Fraction(1)]
for n in range(1,36):
    B.append(-sum(Fraction(comb(n+1,j))*B[j] for j in range(n))/Fraction(n+1))
irregular37=[k for k in range(2,36,2) if B[k].numerator%37==0]
assert irregular37==[32]
assert 6*6%37==36 and pow(6,32,37)==1
character_checks=0
for p in (5,13,17,37):
    a=next(x for x in range(2,p) if x*x%p==p-1)
    for k in range(2,p-1,2):
        assert pow(a,k,p)==pow(-1,k//2,p)
        character_checks+=1

names=['SIGN_SWAP_INVOLUTION_DESCENT.md','sign_swap_involution_checks.py',
       'GALOIS_STATE_AND_RATIONALITY.md','SECOND_CASE_PAIR_COLLISION.md',
       'HISTORICAL_DESCENT_CONDITIONAL.md','REAL_REFLECTION_PRINCIPALIZATION.md',
       'SUPPORT_CLASS_INVARIANT.md','AUXILIARY_CHARACTER_COVERAGE.md',
       'GLOBAL37_INPUTS.md']
report=dict(scope='Exact algebraic and finite-module checks of a written conditional descent; not whole proof formalization',
            ring_cases=ring_cases,normalized_factor_checks=factor_checks,
            finite_unit_class_checks=module_checks,support_minus_checks=support_checks,
            character_checks=character_checks,negative_control=negative,
            p37=dict(irregular_indices=irregular37,involution_exponent=6,
                     global_input_dependency='GLOBAL37_INPUTS.md section 2 only',
                     uses_precision2_unit_logs=False,uses_B1184=False,
                     uses_auxiliary_class_generators=False),
            conditional_proof_scope='P+ and involution acting trivially on V; optional support-relative version',
            all_primes_covered=False,external_peer_review=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'sign_swap_involution_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(normalized_factor_checks=factor_checks,
                      finite_unit_class_checks=module_checks,
                      support_minus_checks=support_checks,character_checks=character_checks,
                      irregular37=irregular37,all_primes_covered=False)))
