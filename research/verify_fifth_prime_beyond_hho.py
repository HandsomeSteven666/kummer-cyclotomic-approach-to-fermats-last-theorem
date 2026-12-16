"""The p=2147483777 instance of the three-axis Voronoi--Bluestein sieve."""

import argparse
import json
from math import isqrt
from pathlib import Path
import tempfile
import time

import numpy as np
from threadpoolctl import threadpool_limits

from verify_third_prime_beyond_hho import quick_certificate, run
from verify_first_prime_beyond_hho import inverses, powers, small_transform, split_matrix


P=2147483777


def bernoulli_checks(p,g,a,b,n,directory,tile):
    """Read the certified long transforms again, divide every Voronoi multiplier,
    and evaluate the recovered Bernoulli polynomial at three points."""
    file=directory/f"voronoi-{p}.u32"
    state=json.loads((directory/f"voronoi-{p}.json").read_text())
    assert state["parameters"]==[p,g,a,b,n,"Voronoi-v1"] and state["complete_rows"]==a*b
    rows=np.memmap(file,dtype="<u4",mode="r",shape=(a*b,n))
    period,nrows=(p-1)//2,a*b
    mats=(split_matrix(pow(g,2*b*n,p),a,p),split_matrix(pow(g,2*a*n,p),b,p))
    rcrt=np.array([(i//b)*b*n*pow(b*n,-1,a)+(i%b)*a*n*pow(a*n,-1,b)
                   for i in range(nrows)],dtype=np.uint64)%period
    ccrt=nrows*pow(nrows,-1,n)
    factor={}
    for base in {2,g,pow(g,-1,p)}:
        rr=np.array([pow(base,2*int(r)+2,p) for r in rcrt],dtype=np.uint64)
        cc=powers(pow(base,2*ccrt,p),n,p)
        factor[base]=(rr,cc)
    sums=[0,0,0]
    zeros=[]
    kept=0
    start_time=time.monotonic()
    with threadpool_limits(limits=3):
        for start in range(0,n,tile):
            end=min(n,start+tile)
            size=end-start
            raw=np.array(rows[:,start:end],dtype=np.uint64,order="C").reshape(a,b,size)
            layer=np.empty_like(raw)
            for r in range(a):
                layer[r]=small_transform(mats[1],raw[r],p)
            f=small_transform(mats[0],layer.reshape(a,b*size),p).reshape(nrows,size)
            k=2*((rcrt[:,None]+np.arange(start,end,dtype=np.uint64)*ccrt)%period)+2
            def pw(base):
                rr,cc=factor[base]
                return rr[:,None]*cc[start:end]%p
            denom=(pw(g)+(p-1))%p
            excluded=k==p-1
            assert np.array_equal(denom==0,excluded)
            denom[excluded]=1
            bern=(f*k%p)*inverses(denom,p)%p
            bern[excluded]=0
            zero=(bern==0) & ~excluded
            zeros.extend(map(int,k[zero]))
            kept+=int(k.size-excluded.sum())
            terms=bern*(k+1)%p
            sums[0]=(sums[0]+int(terms.sum(dtype=np.uint64)))%p
            for j,base in enumerate((2,pow(g,-1,p)),1):
                sums[j]=(sums[j]+int((terms*pw(base)%p).sum(dtype=np.uint64)))%p
    assert kept==(p-3)//2
    # B0 + 2*X*B1 = 1-X.
    actual=[sums[0],(sums[1]-1)%p,(sums[2]+1-pow(g,-1,p))%p]
    expected=[p-2,p-4,(-2*g*sum(pow(i,-2,p) for i in range(1,g))-2*pow(g,-1,p))%p]
    assert actual==expected
    return {"p":p,"g":g,"tested":kept,"irregular":sorted(zeros),
            "P_at_1":actual[0],"P_at_2":actual[1],"P_at_inverse_g":actual[2],
            "wall_seconds":round(time.monotonic()-start_time,3)}

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true")
    parser.add_argument("--cache",type=Path,default=Path(tempfile.gettempdir())/"fermat-voronoi-hho5")
    parser.add_argument("--certificate",type=Path)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--reconstruct-existing",action="store_true")
    parser.add_argument("--small",action="store_true")
    args=parser.parse_args()
    if not any((args.full,args.certificate,args.small,args.reconstruct_existing)):
        parser.error("select --full or --certificate FILE")
    prime=lambda n: all(n%d for d in range(2,isqrt(n)+1))
    assert [x for x in range(2147483743,2147483784,2) if prime(x)]==[2147483743,P,2147483783]
    if args.full:
        result=run(P,3,64,97,257*673,args.cache,1024)
        if args.output:
            args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    if args.certificate:
        quick_certificate(args.certificate)
    if args.small:
        with tempfile.TemporaryDirectory() as name:
            tiny=Path(name)
            for p,g,a,b,n in ((37,2,2,1,9),(691,3,3,5,23),(2017,5,16,7,9)):
                standard=run(p,g,a,b,n,tiny,4)
                checks=bernoulli_checks(p,g,a,b,n,tiny,4)
                assert checks["irregular"]==standard["irregular"]
    if args.reconstruct_existing:
        checks=bernoulli_checks(P,3,64,97,257*673,args.cache,256)
        initial=args.cache/f"cert-{P}.json"
        if initial.is_file():
            standard=json.loads(initial.read_text(encoding="utf-8"))
            assert all(standard[key]==checks[key] for key in ("p","g","tested","irregular"))
        if args.output:
            data={**result,"independent_reconstruction":checks} if args.full else checks
            args.output.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
        print(json.dumps(checks),flush=True)
