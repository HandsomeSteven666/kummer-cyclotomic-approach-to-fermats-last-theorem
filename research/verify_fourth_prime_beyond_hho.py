"""Disk-backed three-row Rader--Voronoi sieve at 2147483743."""

import argparse
import ctypes
from hashlib import file_digest
from importlib.util import find_spec
import json
from math import gcd, isqrt
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np
from sympy import factorint, isprime
from verify_first_prime_beyond_hho import library
from verify_third_prime_beyond_hho import small_recurrence

TARGET = 2147483743
CONFIGS = {67:(2,2), 79:(3,2), 103:(5,3), 367:(6,2), 607:(3,2), TARGET:(3,2)}


def prime_root(p, g):
    assert isprime(p) and pow(g,p-1,p) == 1
    assert all(gcd(pow(g,(p-1)//r,p)-1,p) == 1 for r in factorint(p-1))


def hardware():
    if not find_spec("pyopencl"):
        local = Path(tempfile.gettempdir())/"flt-opencl-runtime"
        if local.is_dir():
            sys.path.insert(0,str(local))
    import second_prime_goldilocks_ntt as gl
    prime_root(gl.Q,7)
    return gl


def check_parameters(p):
    g,z = CONFIGS[p]
    q = (p-1)//6
    prime_root(p,g)
    prime_root(q,z)
    order = p-1
    for r in factorint(p-1):
        while order%r == 0 and pow(2,order//r,p) == 1:
            order //= r
    assert order in (p-1,(p-1)//2)
    assert order == p-1 or order%2 == 1
    assert 6*q == p-1 and gcd(q,6) == 1
    return q


def direct_coefficients(directory,n,indices):
    answer = {}
    for t in indices:
        totals = [0,0,0]
        with (directory/"v.bin").open("rb") as kernel:
            files = [(directory/f"a{i}.bin").open("rb") for i in range(3)]
            try:
                for left,right in ((0,t+1),(t+1,n)):
                    for j in range(left,right,1<<20):
                        size = min(1<<20,right-j)
                        kernel.seek(4*((t-j-size+1)%n))
                        v = np.fromfile(kernel,dtype="<i4",count=size)[::-1].astype(np.int64)
                        for i,f in enumerate(files):
                            a = np.fromfile(f,dtype=np.int8,count=size)
                            totals[i] += int(np.dot(a,v))
            finally:
                for f in files:
                    f.close()
        for i,total in enumerate(totals):
            with (directory/f"con{i}.bin").open("rb") as f:
                f.seek(8*t)
                assert total == int.from_bytes(f.read(8),"little",signed=True)
        answer[t] = totals
    return answer


def scan(executable,directory,p):
    text = subprocess.check_output([str(executable),"bern",str(directory),str(p)],text=True)
    out = {"p":p,"samples":{},"checksums":{},"zero_frequencies":{},"harmonic_checks":{}}
    irregular=[]
    for line in text.splitlines():
        tag,*values = line.split()
        numbers=list(map(int,values))
        if tag=="sample":
            k,b=numbers
            assert 2<=k<=p-3 and k%2==0 and k not in out["samples"]
            bern = b*k*pow(pow(2,k,p)-1,-1,p)%p
            out["samples"][k] = [b,bern]
            if b==0:
                irregular.append(k)
        elif tag=="checksum":
            out["checksums"][numbers[0]]=numbers[1]
        elif tag=="dc":
            out["zero_frequencies"][numbers[0]]=numbers[1]
        elif tag=="result":
            prime,count,fermat,zeros = numbers
            assert prime==p and count==(p-3)//2 and len(irregular)==zeros
            assert fermat==(pow(2,p-1,p*p)-1)//p
            out["tested"],out["omitted_value"]=count,fermat
        elif tag=="bern":
            count,zeros,positive,full = numbers
            assert count==(p-3)//2 and zeros==len(irregular) and positive==p-3 and full==p-4
            out["bernoulli_checksum"] = full
        elif tag=="harmonic":
            y,value=numbers
            out["harmonic_checks"][y]=value
        else:
            raise ArithmeticError(line)
    assert sorted(out["checksums"]) == [1,2,3,5] and sorted(out["zero_frequencies"]) == [0,1,2]
    assert out["bernoulli_checksum"]==p-4
    assert sorted(out["harmonic_checks"])==[1,2,3,5]
    out["irregular"]=sorted(irregular)
    check_stored(out)
    if p<2000:
        assert len(out["samples"]) == out["tested"]
        small_recurrence(out)
    return out


def check_stored(result):
    p = result["p"]
    check_parameters(p)
    assert result["tested"]==(p-3)//2
    fermat=(pow(2,p-1,p*p)-1)//p
    assert result["omitted_value"]==fermat
    assert {int(y):c for y,c in result["checksums"].items()} == {
        y:((p-1)//2*(1 if y%2 else -1)-fermat*y)%p for y in (1,2,3,5)}
    if "harmonic_checks" in result:
        assert {int(y):c for y,c in result["harmonic_checks"].items()}=={
            y:(-2*y*sum(pow(i,-2,p) for i in range(1,y))-2*pow(y,-1,p))%p for y in (1,2,3,5)}
    dll = library()
    direct = dll.bernoulli_mod_p_harvey
    direct.argtypes = [ctypes.c_uint64,ctypes.c_uint64]
    direct.restype = ctypes.c_uint64
    assert sorted(int(k) for k,(b,_) in result["samples"].items() if not b) == result["irregular"]
    for key,(value,bern) in result["samples"].items():
        k = int(key)
        assert value*k%p == (pow(2,k,p)-1)*bern%p and direct(k,p)==bern


def run(executable,gl,p,directory):
    q=check_parameters(p)
    n=q-1
    h=1
    while h*h<2*n-1:
        h*=2
    assert n*((p-1)//2) < gl.Q//2
    directory.mkdir(parents=True,exist_ok=True)
    gpu=gl.GpuRows(h,min(h,256))
    started=time.monotonic()
    device=gpu.queue.device.name
    signature={"p":p,"h":h,"device":device,"schema":"three-signs-v1"}
    state_path=directory/"rader-state.json"
    state=json.loads(state_path.read_text()) if state_path.is_file() else {"parameters":signature,"stages":{}}
    assert state["parameters"]==signature
    stages=state["stages"]
    def done(label,begin):
        stages[label]=round(time.monotonic()-begin,3)
        tmp=state_path.with_suffix(".part")
        tmp.write_text(json.dumps(state),encoding="utf-8")
        tmp.replace(state_path)
        print(p,label,stages[label],"seconds",flush=True)
    if "inputs" not in stages:
        begin=time.monotonic()
        subprocess.run([str(executable),"inputs",str(directory),str(p)],check=True)
        done("inputs",begin)
    for file,sz in [("a0.bin",1),("a1.bin",1),("a2.bin",1),("v.bin",4)]:
        assert (directory/file).stat().st_size==n*sz
    kernel=directory/"kernel.bin"
    with tempfile.TemporaryDirectory(prefix="stage-",dir=directory) as stage:
        work=Path(stage)
        if "kernel" not in stages:
            begin=time.monotonic()
            gl.forward(gpu,directory/"v.bin",np.int32,work/"spectrum",work)
            (work/"spectrum").replace(kernel)
            done("kernel",begin)
        assert kernel.stat().st_size==8*h*h
        for i in range(3):
            label=f"con{i}"
            dest=directory/(label+".bin")
            if label not in stages:
                begin=time.monotonic()
                side=directory/f"a{i}.bin"
                gl.forward(gpu,side,np.int8,work/"side",work)
                print(p,label,"forward completed",flush=True)
                gl.inverse_product(gpu,work/"side",kernel,work/"product",work)
                (work/"side").unlink()
                gl.fold(side,directory/"v.bin",work/"product",work/"folded",n,h*h)
                (work/"folded").replace(dest)
                (work/"product").unlink()
                done(label,begin)
            assert dest.stat().st_size==8*n
    begin=time.monotonic()
    result=scan(executable,directory,p)
    result["convolution_checks"]=direct_coefficients(directory,n,[0,n//2,n-1])
    hashes={}
    for i in range(3):
        with (directory/f"con{i}.bin").open("rb") as f:
            hashes[i]=file_digest(f,"sha256").hexdigest()
    done("scan_and_checks",begin)
    result.update({"p":p,"q":q,"Rader_root":CONFIGS[p][1],"g":CONFIGS[p][0],
                   "L":h*h,"Q":gl.Q,"device":device,"convolution_sha256":hashes,
                   "stage_seconds":stages,"this_invocation_seconds":round(time.monotonic()-started,3)})
    (directory/"result.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(p,"tested",result["tested"],"irregular",result["irregular"],"complete",flush=True)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--small",action="store_true")
    parser.add_argument("--full",action="store_true")
    parser.add_argument("--cache",type=Path,default=Path(tempfile.gettempdir())/"fermat-rader-hho4")
    parser.add_argument("--reconstruct-existing",action="store_true")
    parser.add_argument("--certificate",type=Path)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if not any((args.full,args.small,args.certificate,args.reconstruct_existing)):
        parser.error("select --small, --full, or --certificate FILE")
    prime=lambda n: all(n%d for d in range(2,isqrt(n)+1))
    assert [j for j in range(2147483713,2147483778,2) if prime(j)] == [2147483713,TARGET,2147483777]
    if args.certificate:
        check_stored(json.loads(args.certificate.read_text(encoding="utf-8")))
    if args.full or args.small or args.reconstruct_existing:
        gl=hardware() if args.full or args.small else None
        with tempfile.TemporaryDirectory() as build:
            exe=Path(build)/"rader.exe"
            subprocess.run(["g++","-O3","-std=c++17",str(Path(__file__).with_name("fourth_prime_rader_io.cpp")),"-o",str(exe)],check=True)
            if args.small:
                for p in CONFIGS:
                    if p!=TARGET:
                        run(exe,gl,p,Path(build)/str(p))
            if args.full:
                result=run(exe,gl,TARGET,args.cache)
                if args.output:
                    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
            if args.reconstruct_existing:
                original=json.loads((args.cache/"result.json").read_text(encoding="utf-8"))
                begin=time.monotonic()
                repeated=scan(exe,args.cache,TARGET)
                for key in ("p","tested","omitted_value","irregular","zero_frequencies","samples","checksums"):
                    assert json.loads(json.dumps(repeated[key]))==original[key]
                original.update({"bernoulli_checksum":repeated["bernoulli_checksum"],
                                 "harmonic_checks":repeated["harmonic_checks"],
                                 "reconstruction_and_isolated_check_seconds":round(time.monotonic()-begin,3)})
                if args.output:
                    args.output.write_text(json.dumps(original,indent=2)+"\n",encoding="utf-8")
                print("full reconstituted Bernoulli checksum",repeated["bernoulli_checksum"],flush=True)
