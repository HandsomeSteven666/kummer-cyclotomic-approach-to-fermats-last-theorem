"""Exact minus class numbers and individual weights from a proper CM subfield."""
import argparse
import json
from math import gcd
from pathlib import Path
import time

import numpy as np
from sympy import Poly, Symbol, factorint, isprime
from verify_first_prime_beyond_hho import powers
from verify_third_prime_beyond_hho import update_json, single_checks


def period_subfield(p,f):
    assert isprime(p) and f%4==0 and (p-1)%f==0
    n=(p-1)//f
    assert n>1 and n%2==1
    assert all(pow(2,(p-1)//s,p)!=1 for s in factorint(p-1))
    assert n*(p-1)<2**64
    d=f//2
    roots=powers(pow(2,f,p),n,p)
    signed=[];bernoulli=[]
    for _ in range(d):
        signed.append(2*int(np.count_nonzero(roots&1))-n)
        total=int(roots.sum(dtype=np.uint64))
        assert total%p==0
        bernoulli.append(2*(total//p)-n)
        roots=(roots*2)%p
    assert signed==[2*(bernoulli[i-1] if i else -bernoulli[-1])-bernoulli[i] for i in range(d)]
    x=Symbol("x")
    coefs=Poly.from_list(bernoulli[::-1],x)
    resultant=int(Poly(x**d+1,x).resultant(coefs))
    h,rem=divmod(abs(resultant),2**(d-1))
    assert rem==0 and h>=1
    root=pow(2,n,p)
    samples={}
    for t in range(1,f,2):
        z=pow(root,t,p);b=sum(v*pow(z,i,p) for i,v in enumerate(signed))%p
        k=n*t+1
        samples[k]=(b,b*k*pow(pow(2,k,p)-1,-1,p)%p)
    assert (gcd(h,p)==1)==all(bern!=0 for _,bern in samples.values())
    return {"p":p,"f":f,"index":n,"signed_periods":signed,"period_polynomial":bernoulli,
            "relative_class_number":h,"norm":resultant,"relative_class_number_mod_p":h%p,
            "samples":samples,"irregular_weights":sorted(k for k,(_,v) in samples.items() if not v)}


def check_array(cert,path):
    p=cert["p"];n=(p-1)//172;m=86
    if path.stat().st_size!=4*m*n:
        raise ArithmeticError("incorrect size for the Bernoulli table")
    with path.open("rb") as f:
        for key,(_,value) in cert["samples"].items():
            ell=(int(key)-2)//2
            f.seek(4*((ell%n)*m+ell%m))
            assert int.from_bytes(f.read(4),"little")==value


def verify_period_certificate(cert):
    """Recompute the algebraic norm by fraction-free integer matrix elimination."""
    p,f=cert["p"],cert["f"]
    d=f//2;n=cert["index"]
    e=cert["period_polynomial"];t=cert["signed_periods"]
    assert p-1==f*n and len(e)==len(t)==d
    assert t==[2*(e[i-1] if i else -e[-1])-e[i] for i in range(d)]
    matrix=[[e[i-j] if i>=j else -e[i-j+d] for j in range(d)] for i in range(d)]
    denominator=sign=1
    for k in range(d-1):
        if matrix[k][k]==0:
            i=next(i for i in range(k+1,d) if matrix[i][k])
            matrix[k],matrix[i]=matrix[i],matrix[k]
            sign=-sign
        pivot=matrix[k][k]
        for i in range(k+1,d):
            scalar=matrix[i][k]
            for j in range(k+1,d):
                value,rem=divmod(pivot*matrix[i][j]-scalar*matrix[k][j],denominator)
                assert rem==0
                matrix[i][j]=value
        denominator=pivot
    det=sign*matrix[-1][-1]
    assert det==cert["norm"] and abs(det)==cert["relative_class_number"]*2**(d-1)
    assert cert["relative_class_number"]%p==cert["relative_class_number_mod_p"]
    re=sum(c*((-1)**(i//2)) for i,c in enumerate(e) if i%2==0)
    im=sum(c*((-1)**(i//2)) for i,c in enumerate(e) if i%2==1)
    assert [re,im]==cert["quartic_B1"]
    assert re*re+im*im==2*cert["quartic_relative_class_number"]
    assert sorted(map(int,cert["samples"]))==[1+n*t for t in range(1,f,2)]
    root=pow(2,n,p)
    for key,(b,bern) in cert["samples"].items():
        k=int(key);z=pow(root,(k-1)//n,p)
        assert sum(v*pow(z,i,p) for i,v in enumerate(t))%p==b
        assert k*b%p==(pow(2,k,p)-1)*bern%p


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true")
    parser.add_argument("--small",action="store_true")
    parser.add_argument("--output",type=Path)
    parser.add_argument("--certificate",type=Path)
    parser.add_argument("--array",type=Path)
    args=parser.parse_args()
    if not any((args.small,args.full,args.certificate)):
        parser.error("select --small, --full or --certificate FILE")
    if args.small:
        for p,f in [(13,4),(29,4),(37,4),(101,20)]:
            c=period_subfield(p,f)
            single_checks(c)
            print(p,f,c["relative_class_number"],c["irregular_weights"],flush=True)
    if args.full:
        p=2147483813;start=time.monotonic()
        large=period_subfield(p,172)
        # Sum class periods down to the degree-four subfield in Z[i].
        coef=large["period_polynomial"]
        re=sum(c*((-1)**(i//2)) for i,c in enumerate(coef) if i%2==0)
        im=sum(c*((-1)**(i//2)) for i,c in enumerate(coef) if i%2==1)
        h4,rem=divmod(re*re+im*im,2)
        assert rem==0 and large["relative_class_number"]%h4==0
        large["quartic_B1"]=[re,im]
        large["quartic_relative_class_number"]=h4
        large["period_seconds"]=round(time.monotonic()-start,3)
        verify_period_certificate(large)
        single_checks(large)
        large["including_FLINT_seconds"]=round(time.monotonic()-start,3)
        if args.output:
            update_json(args.output,large)
        print(p,"h4",h4,"h172",large["relative_class_number"],"zeros",large["irregular_weights"],flush=True)
    if args.certificate:
        stored=json.loads(args.certificate.read_text(encoding="utf-8"))
        verify_period_certificate(stored)
        if args.array:
            check_array(stored,args.array)
        single_checks(stored)
