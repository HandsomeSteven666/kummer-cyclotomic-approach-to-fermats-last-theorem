"""Voronoi sieve at 2147483813 with a separately assembled short Fourier transform."""
import argparse
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import tempfile
import time

import numpy as np
from threadpoolctl import threadpool_limits

from verify_first_prime_beyond_hho import inverses, powers, small_transform, split_matrix
from verify_third_prime_beyond_hho import (checked_parameters, quick_certificate,
                                          run, small_recurrence, update_json)

P=2147483813
PARAM=(P,2,2,43,12485371)
SMALL=((37,2,2,1,9),(691,3,3,5,23),(2017,5,16,7,9))


def interval():
    first,last=2147483783,2147483857
    def prime(t):
        return t>1 and all(t%d for d in range(2,isqrt(t)+1))
    assert [k for k in range(first,last+1,2) if prime(k)]==[first,P,last]
    ds=[5,3,13,7,3,5,11197,3,2207,11,3,157,53,3,17,5,3,7,73,3,5]
    assert len(ds)==(last-P)//2-1 and all(k%d==0 for k,d in zip(range(P+2,last,2),ds))


def joined_transform(p,g,a,b,n,directory,tile):
    """Read the long axes and transform the cyclic group of order m=a*b directly."""
    checked_parameters(p,g,a,b,n)
    m=a*b;period=m*n
    checkpoint=json.loads((directory/f"voronoi-{p}.json").read_text())
    assert checkpoint=={"complete_rows":m,"parameters":[p,g,a,b,n,"Voronoi-v1"]}
    rows=np.memmap(directory/f"voronoi-{p}.u32",mode="r",dtype="<u4",shape=(m,n))
    indices=[(b*r+a*s)%m for r in range(a) for s in range(b)]
    assert sorted(indices)==list(range(m))
    perm=np.argsort(indices)
    matrix=split_matrix(pow(g,2*n,p),m,p)
    assert m*(2*65535)**2<2**53
    short_crt=np.array([i*n*pow(n,-1,m)%period for i in range(m)],dtype=np.uint64)
    long_crt=m*pow(m,-1,n)
    points=tuple(dict.fromkeys((1,2,pow(2,-1,p),pow(3,-1,p),pow(5,-1,p))))
    all_bases=set(points)|{g}
    factors={base:(np.array([pow(base,2*int(r)+2,p) for r in short_crt],dtype=np.uint64),
                   powers(pow(base,2*long_crt,p),n,p)) for base in all_bases if base!=1}
    sums={x:0 for x in points}
    checked=0;zeros=[];omitted=0
    path=directory/f"bernoulli-{p}-crt.u32"
    part=path.with_suffix(".part")
    start_time=time.monotonic()
    with part.open("wb") as out,threadpool_limits(limits=3):
        for start in range(0,n,tile):
            end=min(n,start+tile)
            raw=np.array(rows[perm,start:end],dtype=np.uint64,order="C")
            spectrum=small_transform(matrix,raw,p)
            ell=(short_crt[:,None]+np.arange(start,end,dtype=np.uint64)*long_crt)%period
            k=2*ell+2
            def pw(base):
                row,col=factors[base]
                return row[:,None]*col[start:end]%p
            denom=(p-1+pw(g))%p
            exclude=k==p-1
            assert np.array_equal(denom==0,exclude)
            if np.any(exclude):
                assert int(spectrum[exclude].item())==(pow(g,p-1,p*p)-1)//p
                omitted+=int(exclude.sum())
            denom[exclude]=1
            bern=(k*spectrum%p)*inverses(denom,p)%p
            bern[exclude]=0
            zeros.extend(map(int,k[(bern==0)&~exclude]))
            checked+=int(k.size-exclude.sum())
            terms=bern*(k+1)%p
            assert terms.size*(p-1)<2**64
            for x in points:
                val=terms if x==1 else terms*pw(x)%p
                sums[x]=(sums[x]+int(val.sum(dtype=np.uint64)))%p
            bern[exclude]=p
            np.ascontiguousarray(bern.T,dtype="<u4").tofile(out)
    assert omitted==1 and checked==period-1 and part.stat().st_size==4*period
    for x in points:
        sums[x]=(sums[x]+1-x)%p
    assert sums[2]==p-4
    for d in (1,2,3,5):
        target=(-2*d*sum(pow(i,-2,p) for i in range(1,d))-2*pow(d,-1,p))%p
        assert sums[pow(d,-1,p)]==target
    part.replace(path)
    result={"p":p,"g":g,"m":m,"n":n,"tested":checked,"irregular":sorted(zeros),
            "P_at_2":sums[2],"P_at_inverse_d":{d:sums[pow(d,-1,p)] for d in (1,2,3,5)},
            "file":path.name,"bytes":4*period,"omitted_word":period-1,
            "joined_transform_seconds":round(time.monotonic()-start_time,3)}
    print(p,"independent zero weights",result["irregular"],flush=True)
    update_json(directory/f"recovered-{p}.json",result)
    return result


def reread(result,standard,directory):
    """Scan the completed 32-bit array again and relate its physical indices to even weights."""
    p=result["p"];n=result["n"];m=result["m"];period=m*n
    assert all(result[k]==standard[k] for k in ("p","g","tested","irregular"))
    path=directory/result["file"]
    assert path.stat().st_size==result["bytes"]==4*period
    start=time.monotonic()
    zeros=[];holes=[];digest=sha256()
    with path.open("rb") as f:
        for pos in range(0,period,1<<20):
            raw=f.read(4*min(1<<20,period-pos))
            digest.update(raw)
            words=np.frombuffer(raw,dtype="<u4")
            assert np.all(words<=p)
            holes.extend(pos+int(i) for i in np.flatnonzero(words==p))
            for i in np.flatnonzero(words==0):
                long,short=divmod(pos+int(i),m)
                ell=(short*n*pow(n,-1,m)+long*m*pow(m,-1,n))%period
                zeros.append(2*ell+2)
        assert holes==[period-1] and sorted(zeros)==standard["irregular"]
        for weight,(_,bern) in standard["samples"].items():
            ell=(int(weight)-2)//2
            f.seek(4*((ell%n)*m+ell%m))
            assert int.from_bytes(f.read(4),"little")==bern
    result["sha256"]=digest.hexdigest()
    result["reread_seconds"]=round(time.monotonic()-start,3)
    print(p,"complete Bernoulli array",result["sha256"],flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--small",action="store_true")
    parser.add_argument("--full",action="store_true")
    parser.add_argument("--reconstruct-existing",action="store_true")
    parser.add_argument("--certificate",type=Path)
    parser.add_argument("--cache",type=Path,default=Path(tempfile.gettempdir())/"fermat-voronoi-hho7")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    interval()
    if not any((args.small,args.full,args.reconstruct_existing,args.certificate)):
        parser.error("select --small, --full, --reconstruct-existing or --certificate FILE")
    if args.certificate:
        quick_certificate(args.certificate)
    if args.small:
        with tempfile.TemporaryDirectory() as tmp:
            for params in SMALL:
                directory=Path(tmp)
                result=run(*params,directory,32)
                small_recurrence(result)
                checked=joined_transform(*params,directory,16)
                reread(checked,result,directory)
    if args.full:
        result=run(*PARAM,args.cache,16384)
        if args.output:
            update_json(args.output,result)
    if args.reconstruct_existing:
        standard_path=args.cache/f"cert-{P}.json"
        standard=json.loads(standard_path.read_text(encoding="utf-8"))
        checked=joined_transform(*PARAM,args.cache,8192)
        reread(checked,standard,args.cache)
        if args.output:
            update_json(args.output,checked)
