"""Check the Lehmer--Lehmer--Vandiver unit at the sole irregular direction."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from math import gcd, prod
from pathlib import Path
import subprocess
import tempfile
import time


def build(directory, compiler, sine=False):
    source = Path(__file__).with_name("kummer_point_count_units.cpp")
    text = source.read_bytes()
    old = b"p >= (Word(1) << 31)"
    assert text.count(old) == 1
    widened = text.replace(old, b"p >= (Word(1) << 32)")
    name = "sine" if sine else "units"
    if sine:
        original = b"ring.subtract(ring.subtract(twice_one, positive), negative)"
        assert widened.count(original) == 1
        widened = widened.replace(original,
            b"i <= (p - 1) / 2 ? ring.subtract(positive, negative) : ring.subtract(negative, positive)")
    file = directory / (name + ".cpp")
    file.write_bytes(widened)
    exe = directory / (name + ".exe")
    subprocess.run([compiler, "-std=c++17", "-O3", str(file), "-o", str(exe)], check=True)
    return exe, sha256(text).hexdigest(), sha256(widened).hexdigest()


def native_product(exe, p, ell, xi, k, g, jobs):
    n = (p-1)//2
    def chunk(i):
        args = (p,ell,xi,k,g,i*n//jobs,(i+1)*n//jobs,16)
        s = " ".join(map(str,args)) + "\n"
        proc = subprocess.run([str(exe)],input=s,text=True,capture_output=True,check=True)
        value = int(proc.stdout.strip())
        assert 0 < value < ell
        return value
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        pieces = list(pool.map(chunk,range(jobs)))
    return prod(pieces) % ell, pieces


def small(exe):
    p, k, ell = 37,32,149
    xi = pow(2,4,ell)
    value,_ = native_product(exe,p,ell,xi,k,2,2)
    direct = prod(pow((2-pow(xi,j,ell)-pow(xi,-j,ell)) % ell,
                      pow(j,-k,p),ell) for j in range(1,(p+1)//2)) % ell
    assert value == direct


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler",default="g++")
    parser.add_argument("--jobs",type=int,default=8)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    assert 1 <= args.jobs <= 64
    p,k,e = 2147483713,1244388280,42
    ell = e*p+1
    xi = pow(2,e,ell)
    assert ell < p*p-p and gcd(xi-1,ell) == 1 and pow(xi,p,ell) == 1
    # Every prime divisor of ell is 1 mod p, so ell < p^2 proves primality.
    started = time.perf_counter()
    with tempfile.TemporaryDirectory() as td:
        exe, source_hash, widened_hash = build(Path(td),args.compiler)
        small(exe)
        unit, pieces = native_product(exe,p,ell,xi,k,5,args.jobs)
        symbol = pow(unit,e,ell)
        assert symbol != 1 and pow(symbol,p,ell) == 1
        print("LLV",unit,symbol,flush=True)
        # d=3 acts by the k-th power character on the real-unit direction.
        d = 3
        assert gcd(7,p-1) == 1
        other, other_pieces = native_product(exe,p,ell,pow(xi,d,ell),k,pow(5,7,p),args.jobs)
        assert pow(other,e,ell) == pow(symbol,pow(d,k,p),ell)
        sine_exe,_,sine_hash = build(Path(td),args.compiler,sine=True)
        w = pow(xi,(p+1)//2,ell)
        assert w*w % ell == xi and pow(w,p,ell) == 1
        sine,_ = native_product(sine_exe,p,ell,w,k,5,args.jobs)
        sine_symbol = pow(sine,e,ell)
        assert sine_symbol != 1 and sine_symbol*sine_symbol % ell == symbol
        result = {"p":p,"k":k,"ell":ell,"e":e,"xi":xi,"even_unit":unit,"symbol":symbol,
                  "conjugate_xi":pow(xi,d,ell),"conjugate_unit":other,"conjugate_symbol":pow(other,e,ell),
                  "conjugate_exponent":pow(d,k,p),"chunks":pieces,"conjugate_chunks":other_pieces,
                  "source_sha256":source_hash,"widened_source_sha256":widened_hash,
                  "w":w,"sine_unit":sine,"sine_symbol":sine_symbol,"sine_source_sha256":sine_hash,
                  "wall_seconds":round(time.perf_counter()-started,3)}
        if args.output:
            args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
        print(json.dumps(result),flush=True)
