from pathlib import Path
import json,hashlib

ROOT=Path(__file__).resolve().parent

def field_prime(q):
    return (lambda a,b:(a+b)%q,lambda a,b:a*b%q,lambda a:-a%q)

def f8mul(a,b):
    out=0
    while b:
        if b&1:out^=a
        b>>=1;a<<=1
        if a&8:a^=11
    return out

def check(p,N,z,add,mul,neg):
    def power(a,n):
        out=1
        while n:
            if n%2:out=mul(out,a)
            a=mul(a,a);n//=2
        return out
    def inv(a):
        assert a
        return power(a,N-2)
    def sub(a,b):return add(a,neg(b))
    assert power(z,p)==1 and z!=1
    e=(N-1)//p;h=(p-1)//2
    def eta(w,n):
        phase=((1-n)*pow(2,-1,p))%p
        return mul(power(w,phase),mul(sub(1,power(w,n)),inv(sub(1,w))))
    symbols=[power(eta(z,a),e) for a in range(2,h+1)]
    alltrivial=all(x==1 for x in symbols)
    accepted=[]
    for a in range(p):
        r=power(z,a);A=neg(r);B=1;valid=True
        for j in range(1,p):
            w=power(z,j);left=add(A,mul(B,w));right=add(mul(A,w),B)
            if left and right and power(left,e)!=power(right,e):valid=False;break
        if valid:accepted.append(a)
    assert accepted==(list(range(p)) if alltrivial else [0])
    return dict(p=p,N=N,z=z,e=e,e_divisible_by_p=e%p==0,
                circular_symbols=symbols,all_circular_trivial=alltrivial,
                accepted_root_exponents=accepted,
                scope='Local reflection congruences only; no historical state asserted')

cases=[]
for p,N,g in [(7,43,3),(7,197,2),(7,14197,11),(37,1481,3)]:
    assert len({pow(g,j,N) for j in range(N-1)})==N-1
    z=pow(g,(N-1)//p,N)
    cases.append(check(p,N,z,*field_prime(N)))
cases.append(check(7,8,2,lambda a,b:a^b,f8mul,lambda a:a))
assert cases[1]['e_divisible_by_p']
assert cases[2]['all_circular_trivial']

# Synthetic class module A with characters 3,5; radical with characters 4,2.
# The pairing exponent transforms by character 1, as required for mu_7.
p=7;pairings=0
for b in range(1,p):
    for x in range(p):
        for y in range(p):
            for u,v in [(1,0),(0,1),(1,1)]:
                lhs=(pow(b,3,p)*x*pow(b,4,p)*u+pow(b,5,p)*y*pow(b,2,p)*v)%p
                assert lhs==b*(x*u+y*v)%p
                pairings+=1
high=[(1,0),(6,0)];nonhigh=[(0,0),(0,0)]
assert tuple(sum(x[i] for x in high)%p for i in range(2))==(0,0)
def span(vectors):
    out={(0,0)}
    for x,y in vectors:
        out={( (a+c*x)%p,(b+c*y)%p) for a,b in out for c in range(p)}
    return out
before=span(high+nonhigh);after=span(high)
assert before==after and len(before)==7
ann=[(u,v) for u in range(p) for v in range(p) if all((a*u+b*v)%p==0 for a,b in before)]
assert ann==[(0,v) for v in range(p)]
names=['SUPPORT_CLASS_INVARIANT.md','support_class_invariant_checks.py',
       'SECOND_CASE_CIRCULAR_RESIDUE_CRITERION.md','HISTORICAL_DESCENT_CONDITIONAL.md',
       'SECOND_CASE_PAIR_COLLISION.md','MIXED_DEPTH_RESIDUE_CRITERION.md',
       'BERNOULLI_DEPTH_BRIDGE.md']
report=dict(scope='Local field and synthetic module checks of written support invariant; no universal contradiction',
            finite_fields=cases,synthetic=dict(pairing_checks=pairings,
                    support_span_before=sorted(before),support_span_after=sorted(after),
                    surviving_annihilator=ann,actual_number_field=False),
            sha256={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in names})
(ROOT/'support_class_invariant_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(local_fields=len(cases),characteristic2_verified=True,
                     p_dividing_e_verified=True,positive_all_circular_split_example=True,
                     synthetic_twisted_pairings=pairings,all_FLT_proved=False)))
