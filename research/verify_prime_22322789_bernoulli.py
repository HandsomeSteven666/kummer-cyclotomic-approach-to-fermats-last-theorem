"""Scan B_2,...,B_(p-3) exactly via x*coth(x) in the even power variable.

The full ordinary coefficient vector is checked by multiplication modulo
y^((p-1)/2).  Separately FLINT's scalar Harvey algorithm checks every zero
and sparse nonzero positions in the original Bernoulli normalization.

Reproduce both runs sequentially:
    python verify_prime_22322789_bernoulli.py --prime 22322789 32244029
"""

import argparse
import ctypes as ct
import hashlib
import json
import os
import sys
import time
from contextlib import ExitStack
from pathlib import Path

import flint
import numpy as np
import psutil


WORD = ct.c_uint64
SLONG = ct.c_int64


class Poly(ct.Structure):
    # FLINT nmod_poly_struct, on its 64-bit limb ABI.
    _fields_ = [('coeffs', ct.POINTER(WORD)), ('alloc', SLONG), ('length', SLONG),
                ('mod_n', WORD), ('mod_ninv', WORD), ('mod_norm', WORD)]


def open_flint():
    root=Path(flint.__file__).resolve().parents[1]
    if os.name=='nt':
        libdir=root/'python_flint.libs'
        path=next(libdir.glob('libflint*.dll'))
    elif sys.platform.startswith('linux'):
        path=next((root/'python_flint.libs').glob('libflint*.so*'))
    else:
        raise RuntimeError('Expected a 64-bit Windows or Linux python-flint wheel')
    lib=ct.CDLL(str(path))
    ptr=ct.POINTER(Poly)
    for name,args,result in (
            ('nmod_poly_init2',[ptr,WORD,SLONG],None),
            ('nmod_poly_clear',[ptr],None),
            ('nmod_poly_div_series',[ptr,ptr,ptr,SLONG],None),
            ('nmod_poly_mullow',[ptr,ptr,ptr,SLONG],None),
            ('nmod_poly_equal',[ptr,ptr],ct.c_int),
            ('bernoulli_mod_p_harvey',[WORD,WORD],WORD)):
        fn=getattr(lib,name)
        fn.argtypes=args
        fn.restype=result
    return lib


def scan(lib,p,threads):
    if not __debug__:
        raise RuntimeError('Use unoptimized Python so that every certificate check runs')
    if not 5 <= p < 2**32 or not flint.fmpz(p).is_prime() or ct.sizeof(ct.c_void_p)!=8:
        raise ValueError('Scan requires a prime 5 <= p < 2^32 and a 64-bit process')
    start=time.perf_counter()
    flint.ctx.threads=threads
    n=(p-1)//2
    checks={1,2,3,4,5,n-1,n//2}
    checks.update(1+((n-2)*j)//16 for j in range(17))
    checks={k for k in checks if 1<=k<n}
    proc=psutil.Process()
    with ExitStack() as stack:
        def array_poly():
            out=Poly()
            lib.nmod_poly_init2(ct.byref(out),p,n)
            stack.callback(lib.nmod_poly_clear,ct.byref(out))
            assert out.alloc>=n and out.length==0 and out.mod_n==p
            return out,np.ctypeslib.as_array(out.coeffs,shape=(n,))

        cosh,cosh_coeff=array_poly()
        sinh,sinh_coeff=array_poly()
        result,_=array_poly()
        # Wilson: (p-2)! = 1 (mod p).  Descend to generate both series.
        inv_fact=1
        for k in range(n-1,-1,-1):
            sinh_coeff[k]=inv_fact
            inv_fact=inv_fact*(2*k+1)%p
            cosh_coeff[k]=inv_fact
            inv_fact=inv_fact*(2*k)%p
        cosh.length=n
        sinh.length=n
        assert cosh_coeff[0]==sinh_coeff[0]==1
        filled=time.perf_counter()
        lib.nmod_poly_div_series(ct.byref(result),ct.byref(cosh),ct.byref(sinh),n)
        divided=time.perf_counter()
        # FLINT's public function normalises trailing zero coefficients.
        assert result.length<=n and result.length>0
        assert result.alloc>=n
        result_coeff=np.ctypeslib.as_array(result.coeffs,shape=(n,))
        result_coeff[result.length:]=0
        assert result_coeff[0]==1
        zeros=(2*np.flatnonzero(result_coeff==0)).tolist()
        assert not zeros or (zeros[0]>=2 and zeros[-1]<=p-3)
        digest=hashlib.sha256(result_coeff.astype('<u4').tobytes()).hexdigest()
        check_poly,_=array_poly()
        lib.nmod_poly_mullow(ct.byref(check_poly),ct.byref(result),ct.byref(sinh),n)
        assert lib.nmod_poly_equal(ct.byref(check_poly),ct.byref(cosh))
        multiplied=time.perf_counter()
        checks.update(k//2 for k in zeros)
        spot={}
        for k in sorted(checks):
            # [y^k] sqrt(y)coth(sqrt(y)) = 4^k B_(2k)/(2k)!.
            bn=int(result_coeff[k])*pow(int(cosh_coeff[k])*pow(4,k,p)%p,-1,p)%p
            assert bn==lib.bernoulli_mod_p_harvey(2*k,p)
            spot[2*k]=bn
        usage=proc.memory_info()
        peak=getattr(usage,'peak_wset',None)
        if peak is None and sys.platform.startswith('linux'):
            import resource
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
    end=time.perf_counter()
    return {'p':p,'even_indices_checked':n-1,'irregular_indices':zeros,
            'series_coefficient_sha256_le32_including_constant':digest,
            'all_coefficients_reconstructed':True,'Harvey_checks':spot,
            'flint':flint.__FLINT_VERSION__,'python_flint':flint.__version__,
            'threads':threads,'elapsed_s':round(end-start,3),
            'timings_s':{'fill':round(filled-start,3),'divide':round(divided-filled,3),
                         'full_product_and_scan':round(multiplied-divided,3),
                         'scalar_checks_and_cleanup':round(end-multiplied,3)},
            'peak_working_set_bytes':peak}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--prime',type=int,nargs='+',default=[22322789])
    parser.add_argument('--threads',type=int,default=4)
    args=parser.parse_args()
    library=open_flint()
    for p0,expected in [(7,[]),(37,[32]),(157,[62,110])]:
        assert scan(library,p0,1)['irregular_indices']==expected
    records=[scan(library,prime,args.threads) for prime in args.prime]
    print(json.dumps(records[0] if len(records)==1 else records,indent=2),flush=True)
