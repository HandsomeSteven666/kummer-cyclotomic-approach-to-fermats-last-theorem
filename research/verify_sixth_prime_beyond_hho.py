"""Exact safe-prime Voronoi/Rader sieve, with a cyclic and a negacyclic product."""
import argparse
import ctypes
from hashlib import file_digest, sha256
import json
from math import isqrt
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np
from sympy import discrete_log, divisors, primitive_root
from verify_fourth_prime_beyond_hho import hardware, prime_root
from verify_first_prime_beyond_hho import library
from verify_third_prime_beyond_hho import small_recurrence

TARGET=2147483783
CONFIG={47:5,167:2,563:3,587:2,TARGET:6}
SRC=Path(__file__).with_name("sixth_prime_rader_io.cpp")
PHASE=r"""
__kernel void phase(__global ulong *data,__global const ulong *small,
                    __global const ulong *large,uint lg,uint start){
    uint k=get_global_id(0);
    data[k]=mulq(data[k],mulq(small[k&((1u<<lg)-1)],large[start+(k>>lg)]));
}
"""


def dimensions(p):
    q=(p-1)//2
    prime_root(p,int(primitive_root(p)))
    prime_root(q,CONFIG[p])
    assert 2*q+1==p and q%2==1
    root=2 if pow(2,q,p)==1 else p-2
    assert root!=1 and pow(root,q,p)==1
    n=q-1
    h=1<<((n.bit_length()-1)//2)
    assert 1<=n-h*h and 2*(n-h*h)-1<=h*h
    return q,n,h


class Phase:
    def __init__(self,gl,gpu):
        cl=gl.cl
        self.gl,self.gpu=gl,gpu
        h=gpu.h
        root=pow(7,(gl.Q-1)//(2*h*h),gl.Q)
        assert pow(root,h*h,gl.Q)==gl.Q-1
        self.kernel=cl.Program(gpu.ctx,gl.SOURCE+PHASE).build().phase
        self.roots={}
        for negative in (False,True):
            s=pow(root,-1,gl.Q) if negative else root
            flags=cl.mem_flags.READ_ONLY|cl.mem_flags.COPY_HOST_PTR
            self.roots[negative]=tuple(cl.Buffer(gpu.ctx,flags,hostbuf=arr) for arr in
                (gl.root_powers(s,h),gl.root_powers(pow(s,h,gl.Q),h)))

    def apply(self,values,first,negative):
        gl,gpu=self.gl,self.gpu
        raw=values.astype(np.uint64)
        raw[values<0]-=np.uint64(gl.EPS)
        cl=gl.cl
        cl.enqueue_copy(gpu.queue,gpu.src,raw,is_blocking=True)
        self.kernel(gpu.queue,(gpu.size,),(min(256,gpu.size),),gpu.src,
                    *self.roots[negative],np.uint32(gpu.lg),np.uint32(first))
        cl.enqueue_copy(gpu.queue,raw,gpu.src,is_blocking=True)
        if not negative:
            return raw
        centered=raw.view(np.int64).copy()
        centered[raw>np.uint64(gl.Q//2)]+=gl.EPS
        return centered


def prepare(source,dtype,target,gpu,phase,negative):
    m=gpu.h**2
    with source.open("rb") as inp,target.open("wb") as out:
        inp.seek(m*np.dtype(dtype).itemsize)
        high=np.fromfile(inp,dtype=dtype).astype(np.int64)
        inp.seek(0)
        for first in range(0,gpu.h,gpu.tile):
            data=np.fromfile(inp,dtype=dtype,count=gpu.size).astype(np.int64)
            off=first*gpu.h
            size=min(gpu.size,max(0,len(high)-off))
            if size:
                data[:size]+=(-1 if negative else 1)*high[off:off+size]
            if negative:
                data=phase.apply(data,first,False)
            data.tofile(out)


def stretch(directory,gpu,phase,gl,negative,work):
    for name,dtype in (("a",np.int8),("v",np.int32)):
        prepare(directory/(name+".bin"),dtype,work/"fold",gpu,phase,negative)
        gl.forward(gpu,work/"fold",np.uint64 if negative else np.int64,work/name,work)
        (work/"fold").unlink()
        print("negacyclic" if negative else "cyclic",name,"spectrum complete",flush=True)
    gl.inverse_product(gpu,work/"a",work/"v",work/"product",work)
    (work/"a").unlink()
    (work/"v").unlink()
    if negative:
        with (work/"product").open("rb") as inp,(work/"untwisted").open("wb") as out:
            for first in range(0,gpu.h,gpu.tile):
                data=np.fromfile(inp,dtype=np.int64,count=gpu.size)
                phase.apply(data,first,True).tofile(out)
        (work/"product").unlink()
        (work/"untwisted").replace(directory/"minus.bin")
    else:
        (work/"product").replace(directory/"plus.bin")


def tail_and_fold(directory,n,m):
    count=2*(n-m)-1
    def read_tail(path,dtype):
        with path.open("rb") as f:
            f.seek((n-count)*np.dtype(dtype).itemsize)
            return np.fromfile(f,dtype=dtype).astype(np.int64)
    a=read_tail(directory/"a.bin",np.int8)
    v=read_tail(directory/"v.bin",np.int32)
    tail=np.array([np.dot(a[i:],v[i:][::-1]) for i in range(count)],dtype=np.int64)
    dest=directory/"con.part"
    # The freshly truncated file starts at zero. All summands fit signed 64 bits.
    with dest.open("wb") as f:
        f.truncate(8*n)
    result=np.memmap(dest,dtype=np.int64,mode="r+",shape=(n,))
    def add_at(start,values):
        pos=start%n
        first=min(len(values),n-pos)
        result[pos:pos+first]+=values[:first]
        result[:len(values)-first]+=values[first:]
    with (directory/"plus.bin").open("rb") as plus,(directory/"minus.bin").open("rb") as minus:
        for begin in range(0,m,1<<20):
            size=min(1<<20,m-begin)
            u=np.fromfile(plus,dtype=np.int64,count=size)
            v=np.fromfile(minus,dtype=np.int64,count=size)
            assert len(u)==len(v)==size and np.all(((u^v)&1)==0)
            low=(u+v)//2
            high=(u-v)//2
            overlap=min(size,max(0,len(tail)-begin))
            low[:overlap]-=tail[begin:begin+overlap]
            add_at(begin,low)
            add_at(m+begin,high)
    add_at(2*m,tail)
    result.flush()
    del result
    dest.replace(directory/"con.bin")
    return list(map(int,tail))


def direct_indices(directory,n):
    output={}
    for index in (0,n//2,n-1):
        total=0
        with (directory/"a.bin").open("rb") as signs,(directory/"v.bin").open("rb") as kernel:
            for left,right in ((0,index+1),(index+1,n)):
                for off in range(left,right,1<<20):
                    size=min(1<<20,right-off)
                    kernel.seek(4*((index-off-size+1)%n))
                    v=np.fromfile(kernel,dtype=np.int32,count=size).astype(np.int64)[::-1]
                    a=np.fromfile(signs,dtype=np.int8,count=size)
                    total+=int(np.dot(a,v))
        with (directory/"con.bin").open("rb") as c:
            c.seek(8*index)
            assert total==int.from_bytes(c.read(8),"little",signed=True)
        output[index]=total
    return output


def scan(exe,directory,p):
    reply=subprocess.check_output([str(exe),"bern",str(directory),str(p)],text=True)
    out={"p":p,"samples":{},"checksums":{},"harmonic_checks":{}}
    irregular=[]
    for line in reply.splitlines():
        tag,*rest=line.split()
        fields=list(map(int,rest))
        if tag=="sample":
            k,b=fields
            assert 2<=k<=p-3 and k%2==0 and k not in out["samples"]
            out["samples"][k]=[b,b*k*pow(pow(2,k,p)-1,-1,p)%p]
            if not b:
                irregular.append(k)
        elif tag=="checksum":
            out["checksums"][fields[0]]=fields[1]
        elif tag=="harmonic":
            out["harmonic_checks"][fields[0]]=fields[1]
        elif tag=="dc":
            assert fields[0]==0
            out["dc"]=fields[1]
        elif tag=="result":
            prime,count,fermat,zeros=fields
            assert prime==p and zeros==len(irregular)
            out.update(tested=count,omitted_value=fermat)
        elif tag=="bern":
            count,zeros,positive,full=fields
            assert count==out["tested"] and zeros==len(irregular) and positive==p-3
            out["bernoulli_checksum"]=full
        else:
            raise ArithmeticError(line)
    out["irregular"]=sorted(irregular)
    check_stored(out)
    if p<2000:
        assert len(out["samples"])==out["tested"]
        small_recurrence(out)
    return out


def check_stored(out):
    p=out["p"]
    q,n,h=dimensions(p)
    fermat=(pow(2,p-1,p*p)-1)//p
    assert out["tested"]==q-1 and out["omitted_value"]==fermat and out["bernoulli_checksum"]==p-4
    assert {int(y):v for y,v in out["checksums"].items()}=={
        y:((1 if y%2 else -1)*q-fermat*y)%p for y in (1,2,3,5)}
    assert {int(y):v for y,v in out["harmonic_checks"].items()}=={
        y:(-2*y*sum(pow(j,-2,p) for j in range(1,y))-2*pow(y,-1,p))%p for y in (1,2,3,5)}
    direct=library().bernoulli_mod_p_harvey
    direct.argtypes=[ctypes.c_uint64,ctypes.c_uint64]
    direct.restype=ctypes.c_uint64
    assert sorted(int(k) for k,(b,_) in out["samples"].items() if b==0)==out["irregular"]
    for key,(b,bern) in out["samples"].items():
        k=int(key)
        assert b*k%p==(pow(2,k,p)-1)*bern%p and direct(k,p)==bern
    class_number=reduced_class_number(p)
    chi=1 if pow(2,q,p)==1 else -1
    assert out["dc"]==-chi*(2-chi)*class_number
    samples={int(k):pair for k,pair in out["samples"].items()}
    assert (2*samples[q+1][1]+class_number)%p==0
    if "direct_coefficients" in out:
        coefficients={int(i):v for i,v in out["direct_coefficients"].items()}
        assert sorted(coefficients)==[0,n//2,n-1] and coefficients[0]==n//2
    if "whole_bernoulli_file" in out:
        full=out["whole_bernoulli_file"]
        assert full["bytes"]==4*q and full["omitted_word"]==n//2 and full["dc_word"]==n
        assert out["class_number_minus_p"]==class_number
        assert all(a*v%q==c for _,a,v,c in out["polynomial_evaluations_mod_q"])


def reduced_class_number(p):
    """Count reduced positive primitive forms of fundamental discriminant -p."""
    total=0
    for b in range(1,isqrt(p//3)+1,2):
        norm=(p+b*b)//4
        for a in divisors(norm):
            if b<=a<=isqrt(norm):
                total+=1 if b==a or a*a==norm else 2
    return total


def extra_checks(exe,directory,result):
    p=result["p"]
    q,n,h=dimensions(p)
    z=CONFIG[p]
    count=2*(n-h*h)-1
    root=2 if pow(2,q,p)==1 else p-2
    a=[];v=[]
    for r in range(n-count,n):
        x=pow(root,pow(z,-r,q),p)
        a.append(1 if x%2 else -1)
        x=pow(root,pow(z,r,q),p)
        v.append(x if x<=p//2 else x-p)
    assert result["tail"]==[sum(x*y for x,y in zip(a[i:],reversed(v[i:]))) for i in range(count)]
    check_stored(result)
    begin=time.monotonic()
    rows=subprocess.check_output([str(exe),"cyclic",str(directory),str(p)],text=True)
    values=[list(map(int,line.split())) for line in rows.splitlines()]
    assert [row[0] for row in values]==[z,z*z%q,pow(z,-1,q)]
    assert all(a*v%q==c for _,a,v,c in values)
    result["polynomial_evaluations_mod_q"]=values
    result["class_number_minus_p"]=reduced_class_number(p)
    result["stage_seconds"]["polynomial_evaluation"]=round(time.monotonic()-begin,3)
    print(p,"polynomial evaluations",values,flush=True)
    begin=time.monotonic()
    line=subprocess.check_output([str(exe),"export",str(directory),str(p)],text=True)
    kept,zeros,middle=map(int,line.split())
    assert kept==result["tested"] and zeros==len(result["irregular"])
    path=directory/"bernoulli-rader.u32"
    assert path.stat().st_size==4*q
    digest=sha256()
    holes=[];found=[]
    with path.open("rb") as f:
        for pos in range(0,q,1<<20):
            raw=f.read(4*min(q-pos,1<<20))
            digest.update(raw)
            words=np.frombuffer(raw,dtype="<u4")
            assert np.all(words<=p)
            holes.extend(pos+int(i) for i in np.flatnonzero(words==p))
            for i in np.flatnonzero(words==0):
                h=pos+int(i)
                a=0 if h==n else pow(z,h,q)
                found.append(1+(a if a%2 else a+q))
        assert holes==[n//2] and sorted(found)==result["irregular"]
        for key,(_,bern) in result["samples"].items():
            a=(int(key)-1)%q
            index=int(discrete_log(q,a,z)) if a else n
            f.seek(4*index)
            assert int.from_bytes(f.read(4),"little")==bern
    assert middle==(-result["class_number_minus_p"]*pow(2,-1,p))%p
    result["whole_bernoulli_file"]={"name":path.name,"bytes":4*q,"sha256":digest.hexdigest(),
                                    "omitted_word":n//2,"dc_word":n}
    result["stage_seconds"]["export_and_recheck"]=round(time.monotonic()-begin,3)
    print(p,"full Bernoulli array",digest.hexdigest(),flush=True)


def run(exe,p,directory,gl):
    q,n,h=dimensions(p)
    m=h*h
    assert 2*(n+m//2)*(p//2)<gl.Q//2 and 4*n*(p//2)<2**63
    directory.mkdir(exist_ok=True,parents=True)
    gpu=gl.GpuRows(h,min(h,256))
    phase=Phase(gl,gpu)
    state_file=directory/"stage.json"
    state=json.loads(state_file.read_text()) if state_file.exists() else {"p":p,"stages":{}}
    assert state["p"]==p
    stages=state["stages"]
    def record(label,seconds):
        stages[label]=round(seconds,3)
        part=state_file.with_suffix(".part")
        part.write_text(json.dumps(state),encoding="utf-8")
        part.replace(state_file)
        print(p,label,stages[label],"seconds",flush=True)
    if "inputs" not in stages:
        imported=directory/"input-seconds.txt"
        if imported.exists():
            seconds=float(imported.read_text().strip().replace(",","."))
        else:
            begin=time.monotonic()
            subprocess.run([str(exe),"inputs",str(directory),str(p)],check=True)
            seconds=time.monotonic()-begin
        record("inputs",seconds)
    assert (directory/"a.bin").stat().st_size==n and (directory/"v.bin").stat().st_size==4*n
    with tempfile.TemporaryDirectory(prefix="ntt-",dir=directory) as build:
        work=Path(build)
        for label,negative in (("plus",False),("minus",True)):
            if label not in stages:
                begin=time.monotonic()
                stretch(directory,gpu,phase,gl,negative,work)
                record(label,time.monotonic()-begin)
            assert (directory/(label+".bin")).stat().st_size==8*m
    if "fold" not in stages:
        begin=time.monotonic()
        state["tail"]=tail_and_fold(directory,n,m)
        record("fold",time.monotonic()-begin)
    begin=time.monotonic()
    result=scan(exe,directory,p)
    print(p,"irregular",result["irregular"],flush=True)
    record("spectrum_and_FLINT",time.monotonic()-begin)
    begin=time.monotonic()
    result["direct_coefficients"]=direct_indices(directory,n)
    with (directory/"con.bin").open("rb") as f:
        result["convolution_sha256"]=file_digest(f,"sha256").hexdigest()
    record("integer_checks_and_sha256",time.monotonic()-begin)
    result.update(q=q,g=int(primitive_root(p)),Rader_root=CONFIG[p],L=m,Q=gl.Q,
                  device=gpu.queue.device.name,stage_seconds=stages,tail=state["tail"])
    extra_checks(exe,directory,result)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--small",action="store_true")
    parser.add_argument("--full",action="store_true")
    parser.add_argument("--certificate",type=Path)
    parser.add_argument("--check-existing-products",type=Path)
    parser.add_argument("--cache",type=Path,default=Path(tempfile.gettempdir())/"fermat-rader-hho6")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if not any((args.small,args.full,args.certificate,args.check_existing_products)):
        parser.error("select --small, --full or --certificate FILE")
    if args.certificate:
        check_stored(json.loads(args.certificate.read_text(encoding="utf-8")))
    if args.small or args.full or args.check_existing_products:
        gl=hardware() if args.small or args.full else None
        with tempfile.TemporaryDirectory() as build:
            directory=Path(build)
            exe=directory/"rader.exe"
            subprocess.run(["g++","-O3","-std=c++17",str(SRC),"-o",str(exe)],check=True)
            if args.small:
                for p in CONFIG:
                    if p!=TARGET:
                        run(exe,p,directory/str(p),gl)
            if args.full:
                result=run(exe,TARGET,args.cache,gl)
                if args.output:
                    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
            if args.check_existing_products:
                result=json.loads(args.check_existing_products.read_text(encoding="utf-8"))
                extra_checks(exe,args.cache,result)
                if args.output:
                    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
