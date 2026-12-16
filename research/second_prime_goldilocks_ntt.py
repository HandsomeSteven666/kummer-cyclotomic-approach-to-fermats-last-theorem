"""Disk-backed exact Rader convolutions for 2147483693 (NumPy and PyOpenCL).

The I/O helper creates a0.bin, a1.bin and v.bin. This program writes con0.bin
and con1.bin. A private temporary subdirectory holds intermediate transforms.
"""
import argparse
import math
import tempfile
import time
from pathlib import Path

import numpy as np
import pyopencl as cl


Q = (1 << 64) - (1 << 32) + 1
EPS = (1 << 32) - 1
N = (1 << 29) + 10
P = 2147483693

SOURCE = r"""
#define Q 0xffffffff00000001UL
#define EPS 0xffffffffUL
ulong addq(ulong a, ulong b) {
    ulong r = a + b;
    return r < a ? r + EPS : (r >= Q ? r-Q : r);
}
ulong subq(ulong a, ulong b) { return a-b+(a<b ? Q : 0UL); }
ulong mulq(ulong a, ulong b) {
    ulong hi = mul_hi(a,b), lo = a*b;
    lo = lo >= Q ? lo-Q : lo;
    return addq(subq(lo,hi>>32), (hi&EPS)*EPS);
}
__kernel void reorder(__global const ulong *src, __global ulong *out,
                      __global const uint *rev, uint mask) {
    uint k=get_global_id(0);
    out[(k&~mask)+rev[k&mask]]=src[k];
}
__kernel void butterflies(__global ulong *d, __global const ulong *alpha,
                          uint step, uint shift) {
    uint k=get_global_id(0), j=k&(step-1), i=((k-j)<<1)+j;
    ulong u=d[i], t=mulq(d[i+step],alpha[j<<shift]);
    d[i]=addq(u,t);
    d[i+step]=subq(u,t);
}
__kernel void twist(__global ulong *d, __global const ulong *alpha,
                    __global const ulong *omega, uint lg, uint first) {
    uint k=get_global_id(0), mask=(1u<<lg)-1;
    uint exponent=(first+(k>>lg))*(k&mask);
    d[k]=mulq(mulq(d[k],alpha[exponent>>lg]),omega[exponent&mask]);
}
__kernel void pointwise(__global ulong *out, __global const ulong *other) {
    uint k=get_global_id(0); out[k]=mulq(out[k],other[k]);
}
__kernel void scale(__global ulong *out, ulong factor) {
    uint k=get_global_id(0); out[k]=mulq(out[k],factor);
}
"""


def root_powers(base, count):
    powers = [1]
    for _ in range(count-1):
        powers.append(powers[-1]*base % Q)
    return np.array(powers, dtype=np.uint64)


class GpuRows:
    def __init__(self, h, tile):
        devices = [d for p in cl.get_platforms() for d in p.get_devices()
                   if d.type & cl.device_type.GPU]
        device = max(devices, key=lambda d: d.global_mem_size)
        self.ctx = cl.Context([device])
        self.queue = cl.CommandQueue(self.ctx)
        program = cl.Program(self.ctx, SOURCE).build()
        self.ops = {name: cl.Kernel(program, name) for name in
                    ("reorder", "butterflies", "twist", "pointwise", "scale")}
        self.h, self.tile, self.lg = h, tile, h.bit_length()-1
        assert h == 1 << self.lg and h % tile == 0
        self.size = h*tile
        flags = cl.mem_flags
        self.src = cl.Buffer(self.ctx, flags.READ_WRITE, self.size*8)
        self.out = cl.Buffer(self.ctx, flags.READ_WRITE, self.size*8)
        def constant(array):
            return cl.Buffer(self.ctx, flags.READ_ONLY | flags.COPY_HOST_PTR,
                             hostbuf=array)
        reverse = np.array([int(f"{i:0{self.lg}b}"[::-1], 2) for i in range(h)],
                           dtype=np.uint32)
        self.reverse = constant(reverse)
        self.roots = {}
        root = pow(7, (Q-1)//(h*h), Q)
        assert pow(root, h*h//2, Q) == Q-1
        for inv in (False, True):
            w = pow(root, -1, Q) if inv else root
            self.roots[inv] = (constant(root_powers(pow(w,h,Q), h)),
                               constant(root_powers(w, h)))

    def transform(self, data, inv, twist_at=None, other=None, divide=False):
        data = np.ascontiguousarray(data, dtype=np.uint64)
        h, lg, size = self.h, self.lg, self.size
        assert data.shape == (self.tile, h)
        group = min(256, size//2)
        alpha, omega = self.roots[inv]
        queue, ops = self.queue, self.ops
        cl.enqueue_copy(queue, self.src, data, is_blocking=True)
        if other is not None:
            cl.enqueue_copy(queue, self.out, other, is_blocking=True)
            ops["pointwise"](queue,(size,),(group,),self.src,self.out)
        ops["reorder"](queue,(size,),(group,),self.src,self.out,self.reverse,np.uint32(h-1))
        for j in range(lg):
            ops["butterflies"](queue,(size//2,),(group,),self.out,alpha,
                               np.uint32(1<<j),np.uint32(lg-j-1))
        if twist_at is not None:
            ops["twist"](queue,(size,),(group,),self.out,alpha,omega,
                         np.uint32(lg),np.uint32(twist_at))
        if divide:
            ops["scale"](queue,(size,),(group,),self.out,np.uint64(pow(h*h,-1,Q)))
        cl.enqueue_copy(queue, data, self.out, is_blocking=True)
        return data


def write_transpose(dest, chunk, start, h, tile):
    # Store tiles in transposed-axis-major order, with both within-tile axes transposed.
    for col in range(0, h, tile):
        dest.seek(8*(col*h + start*tile))
        np.ascontiguousarray(chunk[:,col:col+tile].T).tofile(dest)


def read_tiles(source, h, tile):
    raw = np.fromfile(source, dtype=np.uint64, count=h*tile)
    return raw.reshape(h//tile,tile,tile).transpose(1,0,2).reshape(tile,h)


def read_padded(source, size, dtype):
    signed = np.fromfile(source, dtype=dtype, count=size)
    out = np.zeros(size, dtype=np.uint64)
    block = signed.astype(np.uint64)
    block[signed < 0] -= np.uint64(EPS)
    out[:signed.size] = block
    return out


def forward(gpu, source, dtype, target, temp):
    h, tile = gpu.h, gpu.tile
    first, second = temp/"first.tmp", temp/"second.tmp"
    with source.open("rb") as src, first.open("wb") as mid:
        for row in range(0,h,tile):
            data = read_padded(src,h*tile,dtype).reshape(tile,h)
            write_transpose(mid,data,row,h,tile)
    with first.open("rb") as src, second.open("wb") as mid:
        for row in range(0,h,tile):
            data = gpu.transform(read_tiles(src,h,tile),False,twist_at=row)
            write_transpose(mid,data,row,h,tile)
    first.unlink()
    with second.open("rb") as mid, target.open("wb") as out:
        for row in range(0,h,tile):
            gpu.transform(read_tiles(mid,h,tile),False).tofile(out)
    second.unlink()


def inverse_product(gpu, left, right, target, temp):
    h, tile = gpu.h, gpu.tile
    first, second = temp/"first.tmp", temp/"second.tmp"
    with left.open("rb") as lhs, right.open("rb") as rhs, first.open("wb") as mid:
        for row in range(0,h,tile):
            a = np.fromfile(lhs,dtype=np.uint64,count=h*tile).reshape(tile,h)
            b = np.fromfile(rhs,dtype=np.uint64,count=h*tile)
            out = gpu.transform(a,True,twist_at=row,other=b)
            write_transpose(mid,out,row,h,tile)
    with first.open("rb") as mid, second.open("wb") as transposed:
        for row in range(0,h,tile):
            out = gpu.transform(read_tiles(mid,h,tile),True,divide=True)
            write_transpose(transposed,out,row,h,tile)
    first.unlink()
    with second.open("rb") as transposed, target.open("wb") as out:
        for row in range(0,h,tile):
            canonical = read_tiles(transposed,h,tile)
            centered = canonical.view(np.int64).copy()
            centered[canonical > np.uint64(Q//2)] += EPS
            centered.tofile(out)
    second.unlink()


def fold(left,right,w_file,target,n,length):
    high_count = max(0,2*n-1-length)
    high = np.zeros(high_count,dtype=np.int64)
    if high_count:
        with left.open("rb") as a, right.open("rb") as v:
            a.seek(n-high_count)
            v.seek(4*(n-high_count))
            a_tail=np.fromfile(a,dtype=np.int8).astype(np.int64)
            v_tail=np.fromfile(v,dtype=np.int32).astype(np.int64)
        for s in range(high_count):
            high[s]=np.dot(a_tail[s:],v_tail[s:][::-1])
    with w_file.open("rb") as low, w_file.open("rb") as upper, target.open("wb") as out:
        upper.seek(8*n)
        for t in range(0,n,1<<20):
            m=min(1<<20,n-t)
            c=np.fromfile(low,dtype=np.int64,count=m)
            if t<high_count:
                k=min(m,high_count-t)
                c[:k]-=high[t:t+k]
            avail=max(0,min(m,length-n-t))
            if avail:
                c[:avail]+=np.fromfile(upper,dtype=np.int64,count=avail)
            s=max(0,t+n-length)
            k=min(m-avail,high_count-s)
            if k>0:
                c[avail:avail+k]+=high[s:s+k]
            c.tofile(out)


def run(directory,n,h,tile):
    for prime in (2,3,5,17,257,65537):
        assert math.gcd(pow(7,(Q-1)//prime,Q)-1,Q)==1
    assert pow(7,Q-1,Q)==1 and Q-1==2**32*3*5*17*257*65537
    for filename,dtype in (("a0.bin",1),("a1.bin",1),("v.bin",4)):
        assert (directory/filename).stat().st_size==n*dtype
    gpu=GpuRows(h,tile)
    print("device",gpu.queue.device.name,"N",n,"L",h*h,flush=True)
    start=time.monotonic()
    def status(label):
        print(f"{time.monotonic()-start:.1f}s {label}",flush=True)
    with tempfile.TemporaryDirectory(prefix="gold-", dir=directory) as tempname:
        temp=Path(tempname)
        kernel=temp/"kernel.bin"
        status("kernel forward started")
        forward(gpu,directory/"v.bin",np.int32,kernel,temp)
        status("kernel forward completed")
        for i in (0,1):
            side=directory/f"a{i}.bin"
            spectrum=temp/"side.bin"
            product=temp/"product.bin"
            forward(gpu,side,np.int8,spectrum,temp)
            status(f"row {i} forward completed")
            inverse_product(gpu,spectrum,kernel,product,temp)
            status(f"row {i} inverse completed")
            spectrum.unlink()
            output=directory/f"con{i}.bin"
            fold(side,directory/"v.bin",product,output,n,h*h)
            assert output.stat().st_size==8*n
            status(f"row {i} correction completed")
            product.unlink()


def selftest():
    h,tile,n=8,2,42
    rng=np.random.default_rng(173)
    with tempfile.TemporaryDirectory() as tmp:
        directory=Path(tmp)
        v=rng.integers(-(P//2),P//2+1,size=n,dtype=np.int32)
        v.tofile(directory/"v.bin")
        for i in (0,1):
            rng.choice(np.array([-1,1],dtype=np.int8),size=n).tofile(directory/f"a{i}.bin")
        run(directory,n,h,tile)
        for i in (0,1):
            a=np.fromfile(directory/f"a{i}.bin",dtype=np.int8)
            expected=[sum(int(a[j])*int(v[(s-j)%n]) for j in range(n)) for s in range(n)]
            assert list(np.fromfile(directory/f"con{i}.bin",dtype=np.int64))==expected
    print("direct integer convolution passed",flush=True)


def check_weights(directory,weights):
    """Compare randomly accessible integer-convolution entries with FLINT."""
    import ctypes
    from verify_first_prime_beyond_hho import library
    direct=library().bernoulli_mod_p_harvey
    direct.argtypes=[ctypes.c_uint64,ctypes.c_uint64]
    direct.restype=ctypes.c_uint64
    q=(P-1)//4
    m=math.isqrt(N)+1
    babies={}
    power=1
    for j in range(m):
        babies[power]=j
        power=3*power%q
    giant=pow(power,-1,q)
    gq=pow(2,q,P)
    theta=pow(gq,q,P)
    with (directory/"con0.bin").open("rb") as f0,(directory/"con1.bin").open("rb") as f1:
        for k in weights:
            assert 2<=k<=P-3 and k%2==0
            ell=(k-1)*pow(4,-1,q)%q
            target=ell
            a=[]
            if ell:
                for i in range(m):
                    if target in babies:
                        index=(i*m+babies[target])%N
                        break
                    target=target*giant%q
                else:
                    raise ArithmeticError("discrete logarithm missing")
                assert pow(3,index,q)==ell
                for f,base in ((f0,1),(f1,1 if gq%2 else -1)):
                    f.seek(8*index)
                    a.append(base+int.from_bytes(f.read(8),"little",signed=True))
            else:
                for row,base in enumerate((1,1 if gq%2 else -1)):
                    total=base
                    with (directory/f"a{row}.bin").open("rb") as f:
                        while block:=f.read(1<<22):
                            total+=int(np.frombuffer(block,dtype=np.int8).sum(dtype=np.int64))
                    a.append(total)
            t=(k-1)*pow(q,-1,4)%4
            b=(a[0]+pow(theta,t,P)*a[1])*k*pow(pow(2,k,P)-1,-1,P)%P
            expected=direct(k,P)
            if b!=expected:
                raise ArithmeticError(f"FLINT disagrees for {k}: {b} != {expected}")
            print(f"B_{k} = {b} mod {P}",flush=True)


def check_integer_entries(directory,indices):
    """Verify selected entries of both cyclic products directly over the integers."""
    n=(directory/"a0.bin").stat().st_size
    for t in indices:
        assert 0<=t<n
        totals=[0,0]
        with (directory/"a0.bin").open("rb") as a0,(directory/"a1.bin").open("rb") as a1, (directory/"v.bin").open("rb") as v:
            for start,stop in ((0,t+1),(t+1,n)):
                for j in range(start,stop,1<<20):
                    size=min(1<<20,stop-j)
                    v.seek(4*((t-j-size+1)%n))
                    kernel=np.fromfile(v,dtype=np.int32,count=size)[::-1].astype(np.int64)
                    for i,src in enumerate((a0,a1)):
                        sign=np.fromfile(src,dtype=np.int8,count=size).astype(np.int64)
                        totals[i]+=int(np.dot(sign,kernel))
        for i,total in enumerate(totals):
            path=directory/f"con{i}.bin"
            if path.exists():
                with path.open("rb") as f:
                    f.seek(8*t)
                    data=f.read(8)
                    assert len(data)==8 and total==int.from_bytes(data,"little",signed=True)
        print("direct cyclic coefficient",t,totals,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--selftest",action="store_true")
    parser.add_argument("--directory",type=Path)
    parser.add_argument("--small",type=int,choices=[53,149,173,269,389])
    parser.add_argument("--check-weights",type=int,nargs="+")
    parser.add_argument("--check-integers",type=int,nargs="+")
    args=parser.parse_args()
    if args.selftest:
        selftest()
    if args.check_integers:
        if not args.directory:
            parser.error("--check-integers requires --directory")
        check_integer_entries(args.directory,args.check_integers)
    elif args.check_weights:
        if not args.directory:
            parser.error("--check-weights requires --directory")
        check_weights(args.directory,args.check_weights)
    elif args.directory:
        n=(args.small-1)//4-1 if args.small else N
        h=1<<((n.bit_length()+1)//2)
        if h*h<2*n-20:
            h*=2
        assert h*h>=n and 2*n-1-h*h<=19
        run(args.directory,n,h,min(256,h))
    if not args.directory and not args.selftest:
        parser.error("specify --selftest or --directory")
