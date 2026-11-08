"""Finite semidirect models and genuine circular-unit norms, not unknown class numbers."""
from itertools import product
from math import gcd
from pathlib import Path
import hashlib
import json
from global_unit_deep_cocycle_checks import RelativeRing, theta_power

ROOT=Path(__file__).resolve().parent


def mm(A,B,m):
    return [[sum(x*y for x,y in zip(row,col))%m for col in zip(*B)] for row in A]


def group_check(p,m,S,d,p_case):
    n=len(S)
    I=[[int(i==j) for j in range(n)] for i in range(n)]
    powers=[I]
    for _ in range(d):
        powers.append(mm(powers[-1],S,m))
    assert powers[-1]==I
    vectors=list(product(range(m),repeat=n))
    zero=(0,)*n
    identity=(zero,0)

    def apply(i,v):
        return tuple(sum(x*y for x,y in zip(row,v))%m for row in powers[i%d])

    def multiply(x,y):
        v,i=x
        w,j=y
        iw=apply(i,w)
        return (tuple((a+b)%m for a,b in zip(v,iw)),(i+j)%d)

    def inverse(x):
        v,i=x
        return (tuple(-a%m for a in apply(-i,v)),(-i)%d)

    inertia_generator=(zero,1)
    conjugates=set()
    for v in vectors:
        for i in range(d):
            g=(v,i)
            conjugates.add(multiply(multiply(g,inertia_generator),inverse(g)))
    subgroup={identity}
    queue=[identity]
    for x in queue:
        for g in conjugates:
            y=multiply(x,g)
            if y not in subgroup:
                subgroup.add(y)
                queue.append(y)
    commutators={tuple((a-b)%m for a,b in zip(apply(1,v),v)) for v in vectors}
    assert len(subgroup)==d*len(commutators)
    coinvariants=len(vectors)//len(commutators)
    assert (len(vectors)*d)//len(subgroup)==coinvariants
    assert (coinvariants>1)==p_case
    return dict(p=p,module_modulus=m,action=S,inertia_order=d,
                semidirect_order=len(vectors)*d,normal_inertia_closure_order=len(subgroup),
                coinvariant_order=coinvariants,p_extension_model=p_case,
                scope='Abstract finite group; no arithmetic realization claimed')


models=[]
for p in (3,5,7):
    models.append(group_check(p,p,[[1]],p,True))
    models.append(group_check(p,p,[[1,1],[0,1]],p,True))
    models.append(group_check(p,p*p,[[1+p]],p,True))
for p,d in [(5,2),(7,3),(37,18)]:
    a=next(a for a in range(2,p) if pow(a,d,p)==1 and
           all(pow(a,j,p)!=1 for j in range(1,d)))
    models.append(group_check(p,p,[[a]],d,False))


def eta_value(R,a):
    e=((1-a)*pow(2,-1,R.p*R.p))%(R.p*R.p)
    value=R.zero
    for j in range(a):
        value=R.add(value,theta_power(R,j))
    return R.mul(theta_power(R,e),value)


norms=[]
for p in (3,5,7):
    R=RelativeRing(p,3)
    for a in range(2,p):
        eta=eta_value(R,a)
        norm=R.one
        for j in range(p):
            norm=R.mul(norm,R.sigma(eta,j))
        target=R.reduce((R.C.eta(a),)+tuple(R.C.zero for _ in range(p-1)))
        assert norm==target
        norms.append(dict(p=p,a=a,norm_to_base_unit=True,precision=3))

index_checks=0
for p in (5,7,37):
    for d in range(1,2*p+1):
        if gcd(d,p)!=1:
            continue
        assert {d*x%p for x in range(p)}==set(range(p))
        inv=pow(d,-1,p)
        assert all(inv*(d*x)%p==x for x in range(p))
        index_checks+=1

names=['ONE_PRIME_CLASS_PROPAGATION.md','one_prime_class_propagation_checks.py',
       'IRREGULARITY_IN_WILD_UNIT_COCYCLES.md','irregular_wild_cocycle_checks.json',
       'GLOBAL_UNIT_DEEP_COCYCLE.md','global_unit_deep_cocycle_checks.py',
       'GLOBAL37_INPUTS.md','AUXILIARY_CHARACTER_COVERAGE.md']
report=dict(scope='Finite group checks of written class-field proof plus actual norm identities; no unknown class-number computation',
            semidirect_models=models,circular_norms=norms,index_checks=index_checks,
            conditional_full_unit_image_ranks=[
                dict(p=37,rank=17,base_input='GLOBAL37_INPUTS.md section 2'),
                dict(p=103,rank=50,base_input='AUXILIARY_CHARACTER_COVERAGE.md p=103 certificate')],
            p157_upgraded_to_full_unit_image=False,
            vandiver_for_all_primes_proved=False,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'one_prime_class_propagation_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(semidirect_models=len(models),circular_norm_checks=len(norms),
                      prime_to_p_index_checks=index_checks,
                      conditional_full_unit_ranks={'37':17,'103':50},
                      p157_upgraded=False,vandiver_for_all_primes_proved=False)))
