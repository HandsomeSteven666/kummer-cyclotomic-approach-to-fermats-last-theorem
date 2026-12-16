"""Independent degree-2p and finite-sum checks for the Bell digit bounds."""

from argparse import ArgumentParser
from math import gcd

from flint import fmpq, nmod_poly

from verify_first_case_weight_85_cofactor import C, ordered_bells, second_bell_digit


def unit_factorials(p):
    mod = p*p
    units = [1]*(2*p)
    for n in range(1, 2*p):
        units[n] = units[n-1]*(1 if n == p else n) % mod
    inv = [0]*(2*p)
    inv[-1] = pow(units[-1], -1, mod)
    for n in range(2*p-1, 0, -1):
        inv[n-1] = inv[n]*(1 if n == p else n) % mod
    return units, inv


def bell_blocks(p):
    mod = p*p
    units, inv = unit_factorials(p)
    reciprocal = nmod_poly([1]+[-u for u in inv[1:p]], mod).inverse_series_trunc(2*p)
    high_exp = nmod_poly(inv[p:], mod)
    high = (high_exp*reciprocal.truncate(p)**2).truncate(p)
    bells = [int(reciprocal[n])*units[n] % mod for n in range(p)]
    bells += [(p*int(reciprocal[p+s])+int(high[s]))*units[p+s] % mod
              for s in range(p)]
    bern = nmod_poly(inv[1:p], mod).inverse_series_trunc(p-2)
    return bells, [int(bern[j])*units[j] % p for j in range(p-2)]


def linear_digit(bells, m, p):
    return (m*bells[p+m-2]-(m-1)*bells[m-1]) % (p*p)


def boundary_formula(p, m, f, bern):
    # Valid at every first-digit zero. Phi_1(1/2)=0 is handled separately.
    assert f[m-1] % p == 0
    half = pow(2, -1, p)
    low = -3*half*f[m-2]
    rest = 0
    for j in range(2, p-1, 2):
        k = (m-j-1) % (p-1)+1
        phi = 0 if k == 1 else f[k-1]
        if j < m:
            low += bern[j]*pow(j,-1,p)*phi
        else:
            rest += bern[j]*pow(j,-1,p)*phi
    return (low+rest) % p


def quadratic_window():
    import numpy as np
    from numba import njit
    from sympy import primerange

    @njit
    def first_quadratic_digit(p):
        character = -np.ones(p, dtype=np.int64)
        for i in range(1, (p+1)//2):
            character[i*i % p] = 1
        inverse = np.ones(p, dtype=np.int64)
        half = 1
        total = 0
        for i in range(1,p):
            if i > 1:
                inverse[i] = p - (p//i)*inverse[p % i] % p
            half = (half+(half % 2)*p)//2
            total += character[i]*inverse[i]*half
            if i % 1024 == 0:
                total %= p
        return total % p

    primes = [p for p in primerange(7,300001) if p % 4 == 3]
    assert len(primes) == 13015
    assert [p for p in primes if first_quadratic_digit(p) == 0] == [42083]
    print('Quadratic first-digit zeros:', 42083, 'among',len(primes),'prime indices')


def gaussian_coefficient(p):
    half_degree = (p-1)//2
    modulus = p*p
    squares = {i*i % p for i in range(1, half_degree+1)}
    a = [1]
    b = [0]
    for i in range(1, half_degree+1):
        inv = pow(2*i, -1, modulus)
        a.append(a[-1]*(2*i-1)*inv % modulus)
        b.append((-1 if i in squares else 1)*inv % modulus)
    odd = nmod_poly(b, modulus)
    correction = odd**3 * (p*pow(6,-1,modulus) % modulus)
    series = (nmod_poly(a,modulus)*(odd-correction)).truncate(half_degree+1)
    return int(series(pow(2,-1,modulus)))*pow(2,half_degree+1,modulus) % modulus


def run():
    exact = ordered_bells(168)
    for p in (5, 7, 11, 13, 17, 31, 43, 71):
        f, _ = bell_blocks(p)
        assert f == [v % (p*p) for v in exact[:2*p]]
        for m in range(3, p-1, 2):
            assert linear_digit(f,m,p) == second_bell_digit(m,p)
    for p, m, first, second, b in (
            (7351, 6867, 10629546, 0, 4291),
            (8861, 2127, 0, 61389008, 2430),
            (10709, 85, 16320516, 72992544, 10514),
            (42083, 21041, 377021597, 700639867, 21011)):
        f, bern = bell_blocks(p)
        assert f[m-1] == first and bern[p-m] == b
        assert linear_digit(f,m,p) == second == second_bell_digit(m,p)
        assert ((second-first)//p * pow(m,-1,p)) % p == boundary_formula(p,m,f,bern)
        deriv_num = f[m] % p
        deriv_den = (pow(2,m+1,p)-1)*bern[m+1]*pow(m+1,-1,p) % p
        if p == 7351:
            slope = -2*deriv_num*pow(deriv_den,-1,p) % p
            assert (slope,(slope-208)%p,(slope+4328)%p) == (6737,6529,3714)
        print(p,m,first,second,b,'derivatives',deriv_num,deriv_den)
    constant = -fmpq(3,2)*exact[83]+sum(
        fmpq.bernoulli(j)*exact[84-j]/j for j in range(2, 84, 2))
    assert gcd(int(constant.denom()),C) == gcd(int(constant.numer()),C) == 1
    assert gcd(exact[168], C) == 1
    print('T85 modulo C', int(constant.numer())*pow(int(constant.denom()),-1,C)%C)
    for p in (7,11,19,23,31,43,47):
        coeff = [1]+[0]*(p-1)
        squares = {i*i % p for i in range(1,(p+1)//2)}
        for a in squares:
            coeff = [2*c-coeff[(j-a)%p] for j,c in enumerate(coeff)]
        s = 2*coeff[0]-coeff[1]-coeff[p-1]
        v = coeff[1]-coeff[p-1]
        assert s*s+p*v*v == 4*(2**p-1)
        assert gaussian_coefficient(p) == v%(p*p)
    assert gaussian_coefficient(42083) == 8785*42083
    # Exact higher Newton truncations at small weights and depths.
    for p,m,n in ((5,3,2),(7,5,3),(11,5,4),(13,7,5)):
        from math import comb
        mod = p**n
        last = m-1+(n-1)*(p-1)
        vals = [exact[m-1+j*(p-1)] % mod for j in range(n)]
        assert last < len(exact)
        index = m*(p**(n-1)-1)//(p-1)
        answer = 0
        for j in range(n):
            answer += comb(index,j)*vals[0]
            vals = [(v-u) % mod for u,v in zip(vals,vals[1:])]
        # Exact finite period modulo p^n, evaluated as a rational series.
        y = pow(2,-1,mod)
        period = p**n
        total = sum(pow(i,m*p**(n-1)-1,mod)*pow(y,i,mod)
                    for i in range(1,period+1))
        direct = total*y*pow(1-pow(y,period,mod),-1,mod) % mod
        assert answer % mod == direct


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--quadratic-window',action='store_true')
    options = parser.parse_args()
    run()
    if options.quadratic_window:
        quadratic_window()
