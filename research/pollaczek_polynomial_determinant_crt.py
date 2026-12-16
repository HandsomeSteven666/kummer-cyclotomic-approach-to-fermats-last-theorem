"""Independent CRT reconstruction of Pollaczek minors with the 64-bit FLINT 3.6 ABI."""

import ctypes
from concurrent.futures import ProcessPoolExecutor
from ctypes.util import find_library
from functools import cache
from pathlib import Path

import flint
from flint import fmpz, fmpz_mat, fmpz_poly

from verify_first_case_pollaczek_large_prime_denominators import certify_prime


@cache
def library():
    if flint.__FLINT_VERSION__ != '3.6.0' or ctypes.sizeof(ctypes.c_void_p) != 8:
        raise RuntimeError('Use the balanced-radix verifier on other FLINT ABIs.')
    wheel = Path(flint.__file__).resolve().parent.parent/'python_flint.libs'
    bundled = sorted(wheel.glob('libflint*'))
    path = str(bundled[0]) if bundled else find_library('flint')
    if not path:
        raise RuntimeError('The FLINT library corresponding to python-flint was not found.')
    lib = ctypes.CDLL(path)
    ptr, signed, unsigned = ctypes.c_void_p, ctypes.c_int64, ctypes.c_uint64
    for name, result, arguments in (
        ('nmod_poly_mat_init', None, [ptr, signed, signed, unsigned]),
        ('nmod_poly_mat_clear', None, [ptr]),
        ('nmod_poly_mat_entry', ptr, [ptr, signed, signed]),
        ('nmod_poly_mat_det', None, [ptr, ptr]),
        ('nmod_poly_set_coeff_ui', None, [ptr, signed, unsigned]),
        ('nmod_poly_get_coeff_ui', unsigned, [ptr, signed]),
        ('nmod_poly_length', signed, [ptr]),
    ):
        function = getattr(lib,name)
        function.restype, function.argtypes = result, arguments
    return lib


class PolynomialMatrix(ctypes.Structure):
    _fields_ = [('entries',ctypes.c_void_p), ('rows',ctypes.c_int64),
                ('columns',ctypes.c_int64), ('stride',ctypes.c_int64),
                ('modulus',ctypes.c_uint64)]


def modular_determinant(task):
    rows, p = task
    lib = library()
    h = len(rows)
    matrix, scalar = PolynomialMatrix(), PolynomialMatrix()
    lib.nmod_poly_mat_init(ctypes.byref(matrix),h,h,p)
    lib.nmod_poly_mat_init(ctypes.byref(scalar),1,1,p)
    try:
        assert (matrix.rows,matrix.columns,matrix.stride,matrix.modulus)==(h,h,h,p)
        for i,row in enumerate(rows):
            for j,exponent in enumerate(row):
                entry = lib.nmod_poly_mat_entry(ctypes.byref(matrix),i,j)
                lib.nmod_poly_set_coeff_ui(entry,exponent,1)
        out = lib.nmod_poly_mat_entry(ctypes.byref(scalar),0,0)
        lib.nmod_poly_mat_det(out,ctypes.byref(matrix))
        return [lib.nmod_poly_get_coeff_ui(out,k) for k in range(lib.nmod_poly_length(out))]
    finally:
        lib.nmod_poly_mat_clear(ctypes.byref(scalar))
        lib.nmod_poly_mat_clear(ctypes.byref(matrix))


def polynomial_determinant_crt(rows, jobs=7):
    h = len(rows)
    assert h % 2 == 0
    bound = h**(h//2)
    primes, modulus = [], 1
    candidate = (1<<61)-1
    while modulus <= 2*bound:
        if fmpz(candidate).is_prime():
            certify_prime(candidate)
            primes.append(candidate)
            modulus *= candidate
        candidate -= 2
    with ProcessPoolExecutor(max_workers=min(jobs,len(primes))) as pool:
        images = list(pool.map(modular_determinant, ((rows,p) for p in primes)))
    degree_bound = sum(max(row) for row in rows)
    assert all(len(image)<=degree_bound+1 for image in images)
    coefficients = [0]*max(map(len,images))
    product = 1
    for p,image in zip(primes,images):
        inverse = pow(product,-1,p)
        for k,old in enumerate(coefficients):
            residue = image[k] if k<len(image) else 0
            coefficients[k] = old+product*((residue-old)*inverse%p)
        product *= p
    assert product==modulus
    coefficients = [x-modulus if 2*x>modulus else x for x in coefficients]
    assert all(abs(x)<=bound for x in coefficients)
    result = fmpz_poly(coefficients)
    assert result(-2)==fmpz_mat([[(-2)**e for e in row] for row in rows]).det()
    return result
