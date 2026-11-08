from pathlib import Path
from fractions import Fraction
from math import comb,isqrt
import hashlib,json

ROOT=Path(__file__).resolve().parent
def prime(n):return n>1 and all(n%d for d in range(2,isqrt(n)+1))

rows=[]
for p,q,g in [(7,14197,11),(7,197,2),(7,60271,3)]:
    assert prime(q) and (q-1)%p==0
    assert len({pow(g,j,q) for j in range(q-1)})==q-1
    e=(q-1)//p;z=pow(g,e,q)
    symbols=[]
    for a in range(2,(p+1)//2):
        eta=pow(z,((1-a)*pow(2,-1,p))%p,q)*(1-pow(z,a,q))*pow(1-z,-1,q)%q
        symbols.append(pow(eta,e,q))
    roots=[pow(z,j,q) for j in range(1,p)]
    root_symbols=[pow(r,e,q) for r in roots]
    cyclo=(q-1)%(p*p)==0
    assert all(v==1 for v in root_symbols)==cyclo
    rows.append(dict(p=p,ell=q,circular_symbols=symbols,
                     all_circular_trivial=all(x==1 for x in symbols),
                     primitive_roots_are_pth_powers=cyclo))
assert rows[0]['all_circular_trivial'] and not rows[0]['primitive_roots_are_pth_powers']
assert not rows[1]['all_circular_trivial'] and rows[1]['primitive_roots_are_pth_powers']
assert rows[2]['all_circular_trivial'] and rows[2]['primitive_roots_are_pth_powers']

inequalities=[]
for p in (5,7,11):
    for x,y in [(1,4),(2,3),(-2,7),(10,-5),(-10,5)]:
        s=x+y;F=(x**p+y**p)//s
        u=Fraction(x-y,2)
        expanded=sum(Fraction(comb(p,2*j))*Fraction(s,2)**(p-1-2*j)*u**(2*j)
                     for j in range((p+1)//2))
        assert expanded==F and F>=Fraction(abs(s),2)**(p-1)
        inequalities.append([p,x,y])

models=[]
for p in (5,7,11):
    precision=2*p+4;mod=p**precision
    x,z,y=1,p*p,-1+p**(2*p-1)
    assert (pow(x,p,mod)+pow(y,p,mod)-pow(z,p,mod))%mod==0
    assert pow(x,p-1,p**3)==pow(y,p-1,p**3)==1
    value=1-p*p
    assert pow(value,p-1,p*p)==1 and pow(value,p-1,p**3)!=1
    # Explicit local pth root by a finite binomial series, at precision 6.
    level=6;coeff=Fraction(1);root=Fraction(1)
    for j in range(1,2*level):
        coeff=coeff*(Fraction(1,p)-(j-1))/j
        root+=coeff*((-p*p)**j)
    assert root.denominator%p
    c=root.numerator*pow(root.denominator,-1,p**level)%(p**level)
    assert pow(c,p,p**level)==value%(p**level)
    assert pow(c,p-1,p*p)!=1
    models.append(dict(p=p,precision=precision,z=z,y_modulus=y%mod,
                       root_of_x_minus_z_mod_p6=c,
                       scope='Finite p-adic congruence model, not an integer Fermat solution'))
names=['FURTWANGLER_COFACTOR_CONGRUENCES.md','furtwangler_cofactor_checks.py',
       'SECOND_CASE_PRIMARY_RADICAL.md','RATIONAL_PRIME_SPLITTING_PROFILE.md',
       'LOCAL_POWER_FILTRATION.md']
report=dict(scope='Finite residue, inequality and local congruence checks; general necessary conditions have a written proof',
            residue_examples=rows,real_inequality_cases=inequalities,local_models=models,
            source=dict(url='https://arxiv.org/pdf/1304.6179',version='2013-04-23 v1',
                        read_scope='Lemma 2.1 with proof only; no other global result imported'),
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'furtwangler_cofactor_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(residue_examples=len(rows),inequality_cases=len(inequalities),
                     deeper_start_models=len(models),automatic_p2_descent_proved=False,
                     all_FLT_proved=False)))
