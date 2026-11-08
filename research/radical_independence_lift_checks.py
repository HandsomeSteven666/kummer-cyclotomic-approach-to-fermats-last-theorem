from pathlib import Path
from math import isqrt
import hashlib,json

ROOT=Path(__file__).resolve().parent
p,q,g=7,60271,3
assert all(q%d for d in range(2,isqrt(q)+1))
assert len({pow(g,j,q) for j in range(q-1)})==q-1
e=(q-1)//p;t=pow(g,e,q)
assert t==50509 and (q-1)%(p*p)==0
symbols=[]
for a in range(2,(p+1)//2):
    eta=pow(t,((1-a)*pow(2,-1,p))%p,q)*(1-pow(t,a,q))*pow(1-t,-1,q)%q
    symbols.append(pow(eta,e,q))
assert symbols==[1,1]
sp,sl=pow(p,e,q),pow(1-t,e,q)
assert (sp,sl)==(50509,20788) and sp*sl%q==1
assert pow(t,e,q)==1

level=9;mod=q**level;r=2
dlog={pow(g,j,q):j for j in range(q-1)}
def base_root(value):
    exponent=dlog[value%q]
    assert exponent%p==0
    return pow(g,exponent//p,q)

def hensel(target,start):
    target%=mod;root=start;precision=q;trace=[]
    assert pow(root,p,q)==target%q
    derivative=pow(p*pow(root,p-1,q),-1,q)
    for n in range(1,level):
        nextmod=precision*q
        error=(pow(root,p,nextmod)-target%nextmod)%nextmod
        assert error%precision==0
        digit=-(error//precision)*derivative%q
        root+=digit*precision
        assert pow(root,p,nextmod)==target%nextmod
        trace.append(digit);precision=nextmod
    return root,trace

x,z=1,q
y,yt=hensel(pow(z,p,mod)-1,(-t)%q)
c,ct=hensel(x-z,1)
d,dt=hensel(y-z,base_root((-t)%q))
s=(x+y)%mod
assert s%q
atarget=s*pow(pow(p,p*r-1,mod),-1,mod)%mod
a,at=hensel(atarget,base_root(atarget))
b=z*pow(pow(p,r,mod)*a,-1,mod)%mod
assert (pow(x,p,mod)+pow(y,p,mod)-pow(z,p,mod))%mod==0
assert pow(z,p,mod)!=0
assert pow(c,p,mod)==(x-z)%mod and pow(d,p,mod)==(y-z)%mod
assert pow(p,p*r-1,mod)*pow(a,p,mod)%mod==s
assert pow(p,r,mod)*a*b%mod==z
assert (pow(x,p,mod)+pow(y,p,mod))*pow(p*s,-1,mod)%mod==pow(b,p,mod)
assert b%q==0

names=['RADICAL_INDEPENDENCE_LOCAL_LIFT.md','radical_independence_lift_checks.py',
       'FURTWANGLER_COFACTOR_CONGRUENCES.md','RATIONAL_PRIME_SPLITTING_PROFILE.md',
       'HISTORICAL_UNIT_CLASS_DYNAMICS.md']
report=dict(scope='A local compatibility model and a written field-independence argument; not an integer FLT counterexample',
            p=p,ell=q,precision=level,modulus=mod,r_parameter=r,
            circular_symbols=symbols,p_symbol=sp,lambda_symbol=sl,
            local_coordinates=dict(x=x,y=y,z=z,a=a,b=b,c=c,d=d),
            hensel_digits=dict(y=yt,a=at,c=ct,d=dt),
            z_power_nonzero_at_checked_precision=True,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'radical_independence_lift_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(ell=q,precision=level,integer_factorizations_checked=True,
                     p_is_residue_pth_power=False,lambda_is_residue_pth_power=False,
                     integer_FLT_counterexample=False)))
