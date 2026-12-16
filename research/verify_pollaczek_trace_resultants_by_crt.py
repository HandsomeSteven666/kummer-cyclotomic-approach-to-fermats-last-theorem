"""Independent parallel integer resultants with a palindromic Sylvester Gram bound."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path
from tempfile import gettempdir
from time import monotonic

from flint import fmpz, fmpz_mat, fmpz_poly, nmod_poly

from verify_first_case_prime_denominator_131 import load


def palindrome(trace):
    # Horner in the basis 1, T+1/T, T**2+1/T**2, ...
    coeffs = [trace[-1]]
    for a in reversed(trace[:-1]):
        new = [0]+coeffs
        if len(coeffs)>1:
            new[0] = 2*coeffs[1]
        for i in range(2,len(coeffs)):
            new[i-1] += coeffs[i]
        new[0] += a
        coeffs = new
    return coeffs[:0:-1]+coeffs


def gram_bounds(trace, size, lengths):
    coeffs = palindrome(trace)
    products = [sum(x*y for x,y in zip(coeffs,coeffs[h:])) for h in range(size)]
    def bits(k):
        if not k:
            return 0
        gram = fmpz_mat([[products[abs(i-j)] for i in range(k)] for j in range(k)])
        det = gram.det()
        assert det > 0
        return int(det.bit_length())
    block_bits = bits(size)
    return [length//size*block_bits + bits(length%size) for length in lengths]


@cache
def worker_polys(folder, tags):
    return [fmpz_poly(load(Path(folder)/f"trace_{tag}.json.zlib")) for tag in tags]


def crt_pair(x, y):
    a, ab, ac = x
    b, bb, bc = y
    inv = pow(a, -1, b)
    return a*b, ab+a*((bb-ab)*inv % b), ac+a*((bc-ac)*inv % b)


def residue_chunk(job):
    folder, tags, block, index = job
    checkpoint = Path(folder)/f"crt_{index:04d}_{block[0]}_{block[-1]}.hex"
    if checkpoint.exists():
        return tuple(fmpz(int(x,16)) for x in checkpoint.read_text().split())
    polynomials = worker_polys(folder,tags)
    residues = []
    for p in block:
        a,b,c = [nmod_poly(f,p) for f in polynomials]
        residues.append(tuple(map(fmpz,(p,int(a.resultant(b)),int(a.resultant(c))))))
    output = merge_all(residues)
    temp = checkpoint.with_suffix(".tmp")
    temp.write_text(" ".join(hex(int(i)) for i in output),encoding="ascii")
    temp.replace(checkpoint)
    return output


def merge_all(values):
    while len(values)>1:
        merged = [crt_pair(a,b) for a,b in zip(values[::2],values[1::2])]
        if len(values)%2:
            merged.append(values[-1])
        values = merged
    return values[0]


def verify(folder, jobs):
    tags = ("head","row0","row-1")
    data = [load(folder/f"trace_{tag}.json.zlib") for tag in tags]
    a,b,c = [len(f)-1 for f in data]
    headbounds = gram_bounds(data[0],64,[2*b,2*c])
    totals = [headbounds[i]+gram_bounds(f,64,[2*a])[0] for i,f in enumerate(data[1:])]
    # Res(pal(A),pal(B)) is Res(A,B)**2. The Gram determinant is its square.
    bits = max((x+3)//4 for x in totals)
    primes = []
    candidate = (1<<61)-1
    while 60*len(primes) <= bits+1:
        if fmpz(candidate).is_prime():
            primes.append(candidate)
        candidate -= 2
    assert min(primes)>2**60
    print(f"Gram bit bounds {[(x+3)//4 for x in totals]}, {len(primes)} primes, {jobs} workers.",flush=True)
    start = monotonic()
    tasks = [(str(folder),tags,primes[i:i+240],i//240) for i in range(0,len(primes),240)]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        values = list(pool.map(residue_chunk,tasks))
    modulus, left, right = merge_all(values)
    assert modulus.bit_length()>bits+1
    for tag, val in zip(tags[1:], (left,right)):
        signed = val if 2*val<modulus else val-modulus
        result = abs(int(signed))
        assert result.bit_length() <= bits
        path = folder/f"alternate_resultant_{tag}.hex"
        path.write_text(hex(result),encoding="ascii")
        normal = folder/f"resultant_{tag}.hex"
        if normal.exists():
            assert result == int(normal.read_text(),16)
        print(f"{tag}: {result.bit_length()} bits, {monotonic()-start:.1f}s",flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,default=Path(gettempdir())/"flt-pollaczek-131-v1")
    parser.add_argument("--jobs",type=int,default=12)
    options = parser.parse_args()
    verify(options.cache,options.jobs)
