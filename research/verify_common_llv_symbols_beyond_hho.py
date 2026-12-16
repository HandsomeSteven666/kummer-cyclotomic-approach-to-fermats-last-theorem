"""Find one small Lehmer--Lehmer--Vandiver prime for all recorded irregular weights."""

import argparse
import json
from math import gcd
from pathlib import Path
import tempfile
import time

from sympy import isprime
from verify_third_prime_hho_unit import build, native_product, small


def common_certificate(p, g, weights, directory, jobs):
    assert isprime(p) and 2**31 < p < 2**32 and weights
    exe,source_hash,compiled_hash=build(directory,"g++")
    sine_exe,_,sine_hash=build(directory,"g++",sine=True)
    small(exe)
    perm=next(i for i in range(3,100,2) if gcd(i,p-1)==1)
    for e in range(2,p-1,2):
        ell=e*p+1
        if ell>=p*p-p or ell>=2**62:
            raise ArithmeticError("no suitable common auxiliary prime reached")
        if not isprime(ell):
            continue
        t=2
        while pow(t,e,ell)==1:
            t+=1
        xi=pow(t,e,ell)
        assert gcd(xi-1,ell)==1 and pow(xi,p,ell)==1
        w=pow(xi,(p+1)//2,ell)
        assert w*w%ell==xi and pow(w,p,ell)==1
        rows={}
        for k in weights:
            unit,pieces=native_product(exe,p,ell,xi,k,g,jobs)
            symbol=pow(unit,e,ell)
            if symbol==1:
                break
            assert pow(symbol,p,ell)==1
            conjugated,_=native_product(exe,p,ell,pow(xi,3,ell),k,pow(g,perm,p),jobs)
            conjugated_symbol=pow(conjugated,e,ell)
            assert conjugated_symbol==pow(symbol,pow(3,k,p),ell)
            sine,_=native_product(sine_exe,p,ell,w,k,g,jobs)
            sine_symbol=pow(sine,e,ell)
            assert sine_symbol!=1 and sine_symbol*sine_symbol % ell==symbol
            rows[k]={"U":unit,"U_to_e":symbol,"conjugated_U":conjugated,
                     "conjugated_U_to_e":conjugated_symbol,"conjugate_exponent":pow(3,k,p),
                     "Q":sine,"Q_to_e":sine_symbol,"chunks":pieces}
            print("irregular weight",k,"Q^e",sine_symbol,"U^e",symbol,flush=True)
        if len(rows)==len(weights):
            return {"p":p,"g":g,"e":e,"ell":ell,"t":t,"xi":xi,"w":w,"perm":perm,"rows":rows,
                    "original_source_sha256":source_hash,"widened_source_sha256":compiled_hash,
                    "sine_source_sha256":sine_hash}
    raise ArithmeticError("auxiliary primes exhausted")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sieve",type=Path)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--jobs",type=int,default=8)
    args=parser.parse_args()
    assert 1<=args.jobs<=64
    sieve=json.loads(args.sieve.read_text(encoding="utf-8"))
    assert sieve["tested"]==(sieve["p"]-3)//2
    started=time.monotonic()
    with tempfile.TemporaryDirectory() as name:
        result=common_certificate(sieve["p"],sieve["g"],sieve["irregular"],Path(name),args.jobs)
    result["wall_seconds"]=round(time.monotonic()-started,3)
    if args.output:
        args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result),flush=True)
