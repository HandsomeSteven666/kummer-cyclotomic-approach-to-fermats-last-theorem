"""Check the exact contact at a side-axis prime without a global Fermat point."""

from math import gcd, prod

from flint import fmpz

from verify_first_case_pollaczek_large_prime_denominators import certify_prime


def val(number, prime):
    assert number
    k = 0
    while number % prime == 0:
        k += 1
        number //= prime
    return k


def root_model(p, s, w, unit):
    M = (p-1)*(2*p-1)//3
    D0 = p**(p-1)-2**p
    e0, e1 = val(D0, s), 3*w+val(M, s)
    precision = max(e0, e1)+3
    modulus = s**precision
    inverse = pow(p, -1, (s-1)*s**(precision-1))
    def root(y):
        assert gcd(y, s) == 1
        return pow(y, inverse, modulus)
    tau = unit*s**w
    z = root(1+tau**p)
    rsum = sum(pow(z, i, modulus) for i in range(p)) % modulus
    m = root(1+tau)
    v = tau*root(-pow(rsum, -1, modulus)) % modulus
    n = root(p*(tau-z))
    assert (pow(v, p, modulus) - (1-z)) % modulus == 0
    assert (tau**p - pow(z, p, modulus) + 1) % modulus == 0
    x = -p*(m+v)*pow(2*n, -1, modulus) % modulus
    x0 = -p*pow(2*root(-p), -1, modulus) % modulus
    U, D = root(p*pow(rsum, -1, modulus)), root(z-tau)
    multiplier = (m-2*pow(p, -1, modulus)*(x0+1)*tau*U)*pow(D, -1, modulus) % modulus
    cubic = (x-1-(x0-1)*multiplier) % modulus
    assert val(cubic, s) == e1
    assert cubic//s**e1 % s == (M//s**val(M,s))*unit**3*pow(p**3,-1,s) % s
    assert (x == 1 or x % s == 1) == (e0 > 0)
    if e0 != e1:
        assert val(x-1, s) == min(e0, e1)
    else:
        predicted = -p*p*(D0//s**e0)*pow(2**p*(M//s**val(M,s)), -1, s)
        assert ((x-1) % s**(e0+1) == 0) == (unit**3 % s == predicted % s)


def main():
    expected = {7:[31], 19:[104127350297911241008553]}
    models = 0
    for p in (7,11,13,17,19,23,29,31,37,41,43):
        D = p**(p-1)-2**p
        factors = [(int(r),k) for r,k in fmpz(D).factor()]
        assert prod(r**k for r,k in factors) == D
        for r, _ in factors:
            certify_prime(r)
        candidates = [r for r, _ in factors if r % p != 1 and pow(r,p-1,p*p)==1]
        assert candidates == expected.get(p,[])
        for r in candidates:
            assert val(D,r) == 1 and pow(r,p-1,p**3)!=1
        for r in sorted({7, 17, 23, 31} | {r for r, _ in factors if r < 10000}):
            if r == p or (r-1) % p == 0:
                continue
            for w in (1,2):
                for unit in (1,2,-1):
                    root_model(p,r,w,unit)
                    models += 1
    print("All fixed factors certified for p=7..43;", models, "local cubic residues checked")


if __name__ == "__main__":
    main()
