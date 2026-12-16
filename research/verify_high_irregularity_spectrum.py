"""Enumerate every even Bernoulli index using a two-dimensional finite Fourier transform."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
from ctypes.util import find_library
from pathlib import Path
from tempfile import TemporaryDirectory

import flint
import numpy as np
from sympy import bernoulli, factorint

from verify_high_irregularity_descent import ROWS


class Nmod(ct.Structure):
    _fields_ = [(name, ct.c_uint64) for name in ("n", "ninv", "norm")]


def flint_multiplication(p):
    root = Path(flint.__file__).resolve().parent.parent
    libraries = sorted((root / "python_flint.libs").glob("libflint*"))
    name = str(libraries[0]) if libraries else find_library("flint")
    if not name or ct.sizeof(ct.c_void_p) != 8:
        raise RuntimeError("A 64-bit FLINT library with nmod polynomial middle products is required.")
    library = ct.CDLL(name)
    library.nmod_init.argtypes = [ct.POINTER(Nmod), ct.c_uint64]
    modulus = Nmod()
    library.nmod_init(ct.byref(modulus), p)
    multiply = library._nmod_poly_mulmid
    word_ptr, length = ct.c_void_p, ct.c_int64
    multiply.argtypes = [word_ptr,word_ptr,length,word_ptr,length,length,length,Nmod]
    multiply.restype = None
    def middle_product(kernel, values):
        n = len(values)
        out = np.empty(n, dtype=np.uint64)
        multiply(out.ctypes.data,kernel.ctypes.data,len(kernel),values.ctypes.data,n,n-1,2*n-1,modulus)
        return out
    return middle_product


def powers(base, count, p):
    step = min(4096,count)
    head = np.empty(step,dtype=np.uint64)
    value = 1
    for i in range(step):
        head[i] = value
        value = value*base % p
    giant = value
    result = np.empty(count,dtype=np.uint64)
    value = 1
    for i in range(0,count,step):
        n = min(step,count-i)
        result[i:i+n] = head[:n]*value % p
        value = value*giant % p
    return result


def transform_factory(p, generator, size, middle_product):
    # A chirp converts one entire transform into the middle coefficients of an exact product.
    root = pow(generator,(p-1)//(2*size),p)
    assert pow(root,2*size,p) == 1 and pow(root,size,p) == p-1
    table = powers(root,2*size,p)
    squares = np.arange(size,dtype=np.uint64)**2 % (2*size)
    chirp = table[squares]
    reciprocal = table[(2*size-squares)%(2*size)]
    kernel = np.concatenate((reciprocal[:0:-1],reciprocal))
    def transform(values):
        scaled = np.asarray(values,dtype=np.uint64)*chirp % p
        return middle_product(kernel,scaled)*chirp % p
    return transform


def frequency_witness(p, generator, k):
    # Direct O(p) Voronoi sum, restricted here to small control primes.
    return sum(pow(n,k-1,p)*(generator*n//p) for n in range(1,p)) % p


def half_sums(p, generator, indices):
    """Independent half-interval power sums using a different ordering and no Fourier transform."""
    half = (p-1)//2
    g = pow(generator,-1,p)
    assert all(pow(g,(p-1)//q,p)!=1 for q in factorint(p-1))
    weights = [2,4,*indices]
    assert all(pow(2,k,p)!=1 for k in weights)
    width = min(half,65536)
    roots = [g]+[pow(g,k-1,p) for k in weights]
    tiles = [powers(base,width,p) for base in roots]
    jumps = [pow(base,width,p) for base in roots]
    factors = [1]*len(roots)
    sums = [0]*len(weights)
    for start in range(0,half,width):
        n = min(width,half-start)
        residues = tiles[0][:n]*factors[0]%p
        signs = np.where(residues<=half,1,-1).astype(np.int64,copy=False)
        for row in range(len(weights)):
            terms = (tiles[row+1][:n]*factors[row+1]%p).view(np.int64)
            sums[row] = (sums[row]+int(signs@terms))%p
        factors = [a*b%p for a,b in zip(factors,jumps)]
    for row,k in enumerate(weights):
        bernoulli_mod = {2:pow(6,-1,p),4:-pow(30,-1,p)}.get(k,0)
        expected = (pow(2,1-k,p)-2)*bernoulli_mod*pow(k,-1,p)%p
        assert sums[row]==expected,(p,k,sums[row],expected)
    return sums


def full_spectrum(p, generator, outer, workers):
    half = (p-1)//2
    assert half%outer == 0 and all(pow(generator,(p-1)//q,p)!=1 for q in factorint(p-1))
    inner = half//outer
    middle_product = flint_multiplication(p)
    inner_dft = transform_factory(p,generator,inner,middle_product)
    outer_dft = transform_factory(p,generator,outer,middle_product)
    step = pow(generator,outer,p)
    positive = powers(step,inner,p)
    reciprocal = powers(pow(step,-1,p),inner,p)
    omega = generator**2%p
    found, checksums = [], []
    controls = {0,1,2,half//3,half//2,half-1}
    inverse_indices = (0,1,3)
    columns = {m:powers(pow(omega,-m*inner,p),outer,p) for m in inverse_indices}
    starts = {m:1 for m in inverse_indices}
    advances = {m:pow(omega,-m,p) for m in inverse_indices}
    totals = {m:0 for m in inverse_indices}
    with TemporaryDirectory() as tmp:
        table = np.memmap(Path(tmp)/"frequencies.bin",mode="w+",dtype=np.uint32,shape=(outer,inner))
        def first_row(a):
            index = positive*pow(generator,a,p)%p
            inverse = reciprocal*pow(generator,-a,p)%p
            coeff = (2*(generator*index//p) + (p+1-generator))%p
            signal = coeff*inverse % p
            values = inner_dft(signal)
            twist = powers(pow(omega,a,p),inner,p)
            table[a,:] = values*twist%p
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for _ in pool.map(first_row,range(outer)):
                pass
            table.flush()
            # Only one small tile of the transpose is resident at once.
            for t in range(0,inner,128):
                tile = np.ascontiguousarray(table[:,t:t+128].T,dtype=np.uint64)
                for j,values in enumerate(pool.map(outer_dft,tile),t):
                    found.extend(2*(j+inner*int(s)) for s in np.flatnonzero(values==0) if j+inner*int(s))
                    checksums.extend((2*h,int(values[h//inner])) for h in controls if h%inner==j)
                    for m in inverse_indices:
                        subtotal = int((values*columns[m]%p).sum(dtype=np.uint64))
                        totals[m] = (totals[m]+starts[m]*subtotal)%p
                        starts[m] = starts[m]*advances[m]%p
        del table
    for m in inverse_indices:
        n = pow(generator,m,p)
        expected = half*(2*(generator*n//p)+1-generator)*pow(n,-1,p)%p
        assert totals[m]==expected,(m,totals[m],expected)
    return sorted(found),sorted(checksums)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("prime",type=int,choices=[37,157,*ROWS])
    parser.add_argument("--half-sums",action="store_true",help="test each listed weight without the transform")
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    p = args.prime
    generator,outer = {37:(2,3),157:(5,6),381348997:(2,5334),717636389:(2,None),
                       778090129:(21,18696),1496216791:(3,None),1767218027:(2,None)}[p]
    if args.half_sums:
        weights = ROWS[p][1] if p in ROWS else {37:[32],157:[62,110]}[p]
        print(p,"half-interval sums (2, 4, then irregular indices)",half_sums(p,generator,weights))
        raise SystemExit(0)
    if outer is None:
        parser.error("This exponent has a direct --half-sums check; the full transforms cover 381348997 and 778090129.")
    found,checksums = full_spectrum(p,generator,outer,args.workers)
    controls = dict(checksums)
    for k,b in [(2,pow(6,-1,p)),(4,-pow(30,-1,p))]:
        predicted = (pow(generator,k,p)-1)*b*pow(k*pow(generator,k-1,p),-1,p)%p
        assert controls[k]==predicted
    if p in ROWS:
        assert found == ROWS[p][1]
    else:
        expected = [k for k in range(2,p-1,2) if int(bernoulli(k).p)%p==0]
        assert expected == found
        assert all(frequency_witness(p,generator,k or p-1)==value for k,value in checksums)
    print(p, "even indices checked", (p-3)//2, "irregular indices", found, "control frequencies", checksums)
