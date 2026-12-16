"""Exact arithmetic for the rotated moment eliminants and complementary places."""

from math import comb, gcd

from flint import fmpq, fmpz, fmpz_mod_mat, fmpz_mod_ctx, fmpz_mod_poly_ctx, fmpz_poly as Poly
from sympy import primerange, primitive_root


def remove_small_primes(value, n):
    assert value
    value = abs(value)
    for prime in primerange(2, n+2):
        while value % prime == 0:
            value //= prime
    return value


def prime_factors(value):
    result = set()
    product = 1
    for prime, multiplicity in fmpz(value).factor():
        assert prime.is_prime()
        result.add(int(prime))
        product *= prime**multiplicity
    assert product == value
    return result


def check_eliminants():
    z = Poly([0, 1])
    field = 1+z+z**2
    derivative = field
    exceptions = set()
    for n in range(2, 53):
        derivative = field*(z*derivative.derivative()-(n-1)*derivative)
        if n % 2:
            continue
        h, rem = divmod(derivative, z**3-1)
        assert not rem and h.degree() == 2*n-3
        h //= h.content()
        a, b, c = [Poly(h.coeffs()[r::3]) for r in range(3)]
        assert a(z**3)+z*b(z**3)+z**2*c(z**3) == h
        delta = 0
        for f, g in [(a, b+t*c) for t in (0, 1, -1, 2, 3)]+[(b, c+2*a), (c, a-3*b)]:
            delta = gcd(delta, int(f.resultant(g)))
        delta = remove_small_primes(delta, n)
        mid = remove_small_primes(gcd(int(a(-1)), gcd(int(b(-1)), int(c(-1)))), n)
        while (shared := gcd(delta, mid)) > 1:
            delta //= shared
        assert delta == 1
        for v in (mid, 3**(n-1)-1, 2**(n-1)+1, abs(fmpq.bernoulli(n).p)):
            exceptions |= prime_factors(v)
    assert len(exceptions) == 166
    assert max(exceptions) == 126666460791262145845995623466510423795667150182454099541933
    survivors = {p for p in exceptions if p > 3 and pow(2, p-1, p*p) == 1}
    assert survivors == {1093}
    assert sum(pow(i, -2, 1093) for i in range(1, 1093//3+1)) % 1093 == 776
    print("26 orders through 52; 166 certified exceptional prime divisors; all eliminated")


def check_unbounded_family():
    z = Poly([0, 1])
    field = 1+z+z**2
    derivative = field
    primes = {q for q in primerange(5, 300) if q % 3 == 2}
    for n in range(2, max(primes)+2):
        derivative = field*(z*derivative.derivative()-(n-1)*derivative)
        q = n-1
        if q not in primes:
            continue
        h = derivative//(z**3-1)
        constant = pow(-3, (q-1)//2, q)
        expected = constant*z**(q-1)*(z+1)
        assert all(v % q == 0 for v in (h-expected).coeffs())
        assert h[0] % (q*q) and h[h.degree()] % (q*q)
    print("uniform Newton polygon independently checked for", len(primes), "auxiliary primes")


def check_complement():
    p = 11
    f = Poly([comb(p, j)*(-1)**(p-j)*(2 if (p-j) % 3 == 0 else -1)
              for j in range(p)]+[1])
    assert -f.resultant(f.derivative()) == -202811547240443890410160728435953147852
    for prime in primerange(11, 130):
        # Work in F_p[d]/(1+d+d^2), using both components also in the split case.
        # The rows express G_1(tau)=0 and G'_1(tau)=0, constant and d parts.
        # Y_0(tau)=(d^2-d)/2; Y'_0(tau)=d-1.
        half = pow(2, -1, prime)
        rows = [[0, 1, -half, 1], [-1, 1, -1, 0],
                [1, 0, -1, 0], [0, 1, 1, 0]]
        ctx = fmpz_mod_ctx(prime)
        assert fmpz_mod_mat(rows, ctx).rank() > fmpz_mod_mat([r[:3] for r in rows], ctx).rank()
    for p, ell, d, theta in ((11, 67, 37, 38), (17, 409, 355, 352), (23, 12973, 7086, 233)):
        r = d*d % ell
        assert d != 1 and pow(d, 3, ell) == 1 and (ell-1) % p == 0 and (ell-1) % (p*p)
        a, b, c = r-theta, 1-theta, theta
        assert (theta+d) % ell and sum(pow(v, p, ell) for v in (a, b, c)) % ell == 0
        assert (pow(c, p-1, ell)-pow(a, p-1, ell)-pow(b, p-1, ell)) % ell
        assert pow(p*(a+b), (ell-1)//p, ell) == 1
    print("mixed signature, incompatible local jets, three complementary roots checked")


def check_full_local_rows(p):
    """Construct every radical's truncated unit directly at two embeddings of each sign."""
    ctx = fmpz_mod_poly_ctx(p)
    z = ctx([0, 1])
    half, sixth = pow(2, -1, p), pow(6, -1, p)
    delta = pow(int(primitive_root(p)), (p-1)//3, p)
    matrix = []
    for d in (delta, delta**2 % p):
        r = d*d % p
        for h in (1, 3):
            theta = -d+h*z
            scalar = (1+r-2*theta).inverse_series_trunc(3)
            data = []
            for j in range(1, p):
                v = j*z+(j*j*half)*z**2
                # Remove the common factors of d_j and d_1, and the rational
                # constant j. Its principal unit makes no contribution below p-1.
                denominator = (1+half*z+sixth*z**2)*(
                    1+j*half*z+j*j*sixth*z**2).inverse_series_trunc(3)
                num = 1+(1-theta)*scalar*v
                data.append((1+theta*v, 1+theta*pow(r, -1, p)*v, (num*denominator).truncate(3)))
            d1_inv = data[0][2].inverse_series_trunc(3)
            units = [u[k] for k in range(2) for u in data]
            units += [(u[2]*d1_inv).truncate(3) for u in data[1:]]
            jets = [(v-1-half*(v-1)**2).truncate(3) for v in units]
            matrix.extend([[int(poly[k]) for poly in jets]+[int(k == 1)] for k in (1, 2)])
    field = fmpz_mod_ctx(p)
    assert fmpz_mod_mat(matrix, field).rank() == 1+fmpz_mod_mat([r[:-1] for r in matrix], field).rank()


def check_exponential_window():
    for p in (61, 103):
        # Direct finite-field cumulants, independent of the exponential polynomial proof.
        ctx = fmpz_mod_poly_ctx(p)
        y = ctx([0, 1])
        cumulants = [ctx([0]), y]
        for n in range(2, p-1):
            cumulants.append(y*(1-y)*cumulants[-1].derivative())
        d = pow(int(primitive_root(p)), (p-1)//3, p) if p % 3 == 1 else None
        if d is None:
            continue
        for a in range(2, 2+(p-3)//10):
            b = 5*a-5
            for x in range(2, p-1):
                if (x*x+x+1) % p == 0:
                    continue
                u = -d*pow(x-d, -1, p) % p
                v = -d*d*pow(x-d*d, -1, p) % p
                assert any(cumulants[2*j](u) != cumulants[2*j](v) for j in range(a, b+1))
    print("exponential window compared with direct cumulants")


if __name__ == "__main__":
    check_eliminants()
    check_unbounded_family()
    check_complement()
    for prime in (13, 19, 31, 37):
        check_full_local_rows(prime)
    check_exponential_window()
