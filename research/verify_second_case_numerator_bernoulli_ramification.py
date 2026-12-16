"""Numerator and complementary fibers, low Kummer coefficients and marked lifts."""
from math import comb, factorial

from flint import nmod_mpoly_ctx, nmod_poly
from sympy import bernoulli, isprime, n_order, primerange


def check_bernoulli_eigenspaces(p):
    # Lagrange inversion directly on the Eisenstein polynomial, in T**2.
    e = p-1
    length = (p-1)//2
    b = nmod_poly([comb(p, 2*k+1)//p for k in range(length)], p)
    step = b.inverse_series_trunc(length).pow_trunc(2, length)
    power = nmod_poly([1], p)
    absent = []
    for k in range(1, length):
        n = 2*k
        power = power.mul_low(step, length)
        actual = int(power[k])*e*pow(n, -1, p) % p
        num, den = map(int, bernoulli(n).as_numer_denom())
        expected = pow(2, n, p)*(pow(2, n, p)-2)*num*pow(den*n*factorial(n), -1, p) % p
        assert actual == expected, (p, n, actual, expected)
        if not actual:
            absent.append(n)
    assert 2 not in absent
    return absent


def values(p, q):
    powers = [pow(i, p, q) for i in range(q)]
    L = pow(p, p-1, q)
    def h(u, x):
        m, v = powers[(x+u) % q], powers[(x-u) % q]
        return (powers[(L+m-v) % q]+powers[(L-m+v) % q]-powers[(L+m+v) % q]) % q
    return h


def raw(p, u, x, modulus):
    L = pow(p, p-1, modulus)
    m = pow(x+u, p, modulus)
    v = pow(x-u, p, modulus)
    return (pow(L+m-v, p, modulus)+pow(L-m+v, p, modulus)-pow(L+m+v, p, modulus)) % modulus


def lift_root(func, root, q, digits):
    derivative = ((func(root+q, q*q)-func(root, q*q))//q) % q
    if not derivative:
        return None
    for k in range(1, digits):
        base = q**k
        error = func(root, base*q)
        assert error % base == 0
        root += base*(-(error//base)*pow(derivative, -1, q) % q)
    assert func(root, q**digits) == 0
    return root


def two_multiplicities(p):
    results = []
    for axis in (0, 1):
        for q in primerange(2*p+1, 4000):
            if q % p != 1:
                continue
            h = values(p, q)
            for root in range(1, q):
                if (h(root, 0) if axis == 0 else h(0, root)) != 0:
                    continue
                L = pow(p, p-1, q)
                alpha = (1+2*pow(root, p, q)*pow(L, -1, q)) % q
                if axis == 1 and (p*alpha*(alpha-1)-1) % q == 0:
                    continue
                for w in (1, 3, 5):
                    digits = (1+axis)*w+2
                    def lifted(z, modulus):
                        if axis == 0:
                            return raw(p, z, q**w, modulus)
                        return raw(p, q**w, z, modulus)
                    z = lift_root(lifted, root, q, digits)
                    if z is None:
                        break
                    val = raw(p, z, 0, q**digits) if axis == 0 else raw(p, 0, z, q**digits)
                    target = q**((1+axis)*w)
                    assert val % target == 0 and val % (target*q) != 0
                else:
                    results.append((q, root))
                    break
            if len(results) == axis+1:
                break
    assert len(results) == 2
    return results


def intersection_certificates(p, q):
    ctx = nmod_mpoly_ctx.get(("u", "z"), q)
    u, z = ctx.gens()
    L = pow(p, p-1, q)

    def fiber(x, y):
        left, right = (x+y)**p, (x-y)**p
        odd, even = left-right, left+right
        return (L+odd)**p+(L-odd)**p-(L+even)**p

    def normalized(t, scale, constant):
        left, right = (1+t)**p, (1-t)**p
        odd, even = scale*(left-right), scale*(left+right)
        return (constant+odd)**p+(constant-odd)**p-(constant+even)**p

    Fu, Gu, Gz = fiber(0, u), fiber(1, u), fiber(1, z)
    Jz = (L+2*z**p)**p-2*pow(L, p, q)
    triples = [(Fu, Jz, fiber(z, u)),
               (Gu, Jz, normalized(u, z**p, L)),
               (Fu, Gz, normalized(z, u**p, L*z**p))]
    return [int(str(P.resultant(B, 0).resultant(Q, 1))) for P, Q, B in triples]


def check_normalized_norm(p):
    e, L = p-1, p**(p-1)
    for M, N in ((1, 2*p), (-7 if p != 7 else -11, 8*p), (2*p+1, 2*p**2)):
        S = L*N**p//2
        normal = M**(p*e) + S**e//(2*p)
        normal += sum(comb(p, 2*i+1)//p * M**(p*(e-2*i)) * S**(2*i)
                      for i in range(1, (p-3)//2+1))
        homogeneous = L**p*N**(p*e) + sum(
            2*comb(p, 2*k)*L**(p-2*k)*2**(2*k)*M**(2*k*p)*N**(p*(e-2*k))
            for k in range(1, e//2+1))
        assert normal*(2*p)**p == homogeneous
        assert (normal-M**(p*e)) % S**2 == 0 and normal % (p*p) == 1


def check_complementary_derivative(p):
    # Take V=1, alpha=2 after cancelling the constant and dividing the derivative.
    # The resulting reduction is independent of these lifts.
    modulus = p**3
    z = nmod_poly([0, 1], modulus)
    half = pow(2, -1, modulus)
    left, right = (1+z)**p, (1-z)**p
    even, odd = half*(left+right), half*(left-right)
    fiber = (1+odd)**p+(1-odd)**p-2-((1+even)**p-pow(2, p, modulus))
    coeffs = [int(c) for c in fiber.derivative().coeffs()]
    assert all(c % (p*p) == 0 for c in coeffs)
    actual = nmod_poly([c//(p*p) for c in coeffs], p)
    t = nmod_poly([0, 1], p)
    C = pow(2, -1, p)*((1+t)**(p-1)+(1-t)**(p-1))
    D = pow(2, -1, p)*((1+t)**(p-1)-(1-t)**(p-1))
    assert actual == D*(2*D**(p-1)*C-1)
    assert actual.gcd(actual.derivative()) == (t*t-1)**(p-2)
    # At ±1 all higher terms of the second summand vanish after division by p.
    assert int(fiber(1)) % (p*p) == (pow(2, p, p*p)-2) % (p*p)


if __name__ == "__main__":
    for p in primerange(5, 100):
        check_complementary_derivative(p)
        check_normalized_norm(p)
    for p in (37, 1093):
        assert ((pow(2, p, p*p)-2) % (p*p) == 0) == (p == 1093)
    print("complementary fiber derivative and all multiple residual roots: primes 5 through 97")
    for p, expected in ((5, [959, 720, 471]), (7, [561, 41, 675])):
        assert intersection_certificates(p, 1009) == expected
        print("pairwise resultant certificates mod 1009:", p, expected)
    for p in primerange(5, 160):
        missing = check_bernoulli_eigenspaces(p)
        if p in (37, 59, 67):
            print("p, order of 2, missing even eigenspaces:", p, n_order(2, p), missing)
    fixed_examples = {157: [62, 110], 491: [292, 336, 338], 587: [90, 92],
                      607: [304, 592], 691: [12, 200], 1381: [266]}
    for p, expected in fixed_examples.items():
        assert check_bernoulli_eigenspaces(p) == expected
    assert n_order(2, 607) == 303
    for p in (691, 1093):
        missing = check_bernoulli_eigenspaces(p)
        print("p, Kummer rank:", p, (p-3)//2-len(missing))
    assert 32 in check_bernoulli_eigenspaces(37)
    for p in (5, 7, 11):
        print("exact numerator and complementary lifts:", p, two_multiplicities(p))
    for p, witnesses in ((5, (11, 31)), (7, (29, 71)), (37, (149, 593)),
                         (59, (709, 827)), (1093, (4373, 17489))):
        for q in witnesses:
            assert isprime(q) and q % p == 1
            h = values(p, q)
            assert all(h(i, 0) and h(0, i) and h(i, 1) for i in range(q))
        print("three fibers without a root:", p, witnesses)
