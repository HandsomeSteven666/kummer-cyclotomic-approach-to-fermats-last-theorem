from pathlib import Path
import hashlib,json

ROOT=Path(__file__).resolve().parent

def mul(a,b,p,mod):
    c=[0]*p
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[(i+j)%p]=(c[(i+j)%p]+x*y)%mod
    top=c.pop();return [(x-top)%mod for x in c]

def power(a,n,p,mod):
    out=[1]+[0]*(p-2)
    while n:
        if n%2:out=mul(out,a,p,mod)
        a=mul(a,a,p,mod);n//=2
    return out

def bar(a,p,mod):
    c=[0]*p
    for i,x in enumerate(a):c[-i%p]+=x
    top=c.pop();return [(x-top)%mod for x in c]

def log_p_layer(a,p,mod):
    x=power(a,p-1,p,mod);x[0]=(x[0]-1)%mod
    assert all(v%p==0 for v in x)
    x2=mul(x,x,p,mod)
    return [(v-w*pow(2,-1,mod))%mod for v,w in zip(x,x2)]

def projection(a,p,k,mod):
    return sum(pow(i,p*p*k,mod)*a[i] for i in range(1,p-1))*pow(p-1,-1,mod)%mod

models=[];scalar_checks=0
for p,g in [(5,2),(7,3)]:
    mod=p**3;h=(p-1)//2
    coeff=[0]*p;phase=((1-g)*pow(2,-1,p))%p
    for j in range(g):coeff[(phase+j)%p]+=1
    top=coeff.pop();eta=[(x-top)%mod for x in coeff]
    epsilon=power(eta,p*p,p,mod)
    gauge=power(eta,2*p*p,p,mod)
    Le=log_p_layer(epsilon,p,mod)
    assert all(x%(p*p)==0 for x in Le)
    for k in range(2,p-1,2):
        G=[-1%mod]+[(pow(pow(i,p*p,mod),-k,mod)-1)%mod for i in range(1,p-1)]
        assert bar(G,p,mod)==G
        z=[p*x*pow(p-1,-1,mod)%mod for x in G]
        z2=mul(z,z,p,mod)
        r=[(x+y*pow(2,-1,mod))%mod for x,y in zip(z,z2)]
        r[0]=(r[0]+1)%mod
        assert bar(r,p,mod)==r
        beta=mul(epsilon,power(r,p,p,mod),p,mod)
        B=[-x%mod for x in beta]
        Bprime=mul(r,bar(r,p,mod),p,mod)
        LB=log_p_layer(B,p,mod);Lout=log_p_layer(Bprime,p,mod)
        assert all(x%(p*p)==0 for x in LB)
        assert all((p*a-2*(b-c))%mod==0 for a,b,c in zip(Lout,LB,Le))
        alteredB=mul(gauge,B,p,mod);alteredE=mul(gauge,epsilon,p,mod)
        LAB=log_p_layer(alteredB,p,mod);LAE=log_p_layer(alteredE,p,mod)
        assert all((a-b-c+d)%mod==0 for a,b,c,d in zip(LAB,LAE,LB,Le))
        checks=[]
        for j in range(2,p-1,2):
            b,e,out=projection(LB,p,j,mod),projection(Le,p,j,mod),projection(Lout,p,j,mod)
            assert b%(p*p)==e%(p*p)==out%p==0
            rhs=2*((b//(p*p))-(e//(p*p)))%p
            assert out//p%p==rhs
            checks.append([j,b,e,out,rhs]);scalar_checks+=1
        models.append(dict(p=p,k=k,epsilon=epsilon,r=r,B=B,Bprime=Bprime,
                           projection_checks=checks,gauge_combination_invariant=True,
                           scope='Actual local ring model and global units; not a historical state'))

synthetic=[]
for p,alpha,w,c in [(7,1,3,2),(7,1,3,3),(7,0,3,2)]:
    obstruction=2*(w-alpha*c)%p
    for shift in range(p):
        assert 2*((w+alpha*shift)-alpha*(c+shift))%p==obstruction
    synthetic.append(dict(p=p,alpha=alpha,w=w,collision_common_class=c,
                          obstruction=obstruction,restores=(obstruction==0),
                          scope='Synthetic deep-character model; no actual deep number field asserted'))
assert not synthetic[0]['restores'] and synthetic[1]['restores']
assert not synthetic[2]['restores']
names=['DEEP_RESTORATION_TRANSFER.md','deep_restoration_transfer_checks.py',
       'UNIT_SCALING_AND_DEPTH_OBSTRUCTION.md','LOCAL_POWER_FILTRATION.md',
       'ONE_LOG_CHARACTER_DEPTH.md','BERNOULLI_DEPTH_BRIDGE.md','NORM_DEPTH_TRANSFER.md']
report=dict(scope='Exact small local-ring checks of written transfer; no target-collision existence theorem',
            local_ring_models=models,scalar_checks=scalar_checks,synthetic_deep_models=synthetic,
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'deep_restoration_transfer_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(local_ring_models=len(models),scalar_transfer_checks=scalar_checks,
                     nonempty_synthetic_deep_models=len(synthetic),
                     universal_target_collision_proved=False)))
