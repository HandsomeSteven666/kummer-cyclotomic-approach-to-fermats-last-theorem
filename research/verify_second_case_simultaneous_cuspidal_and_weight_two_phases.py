"""Check joint labels, all three local equations and the dimension bounds."""

from collections import Counter
from fractions import Fraction
from itertools import product

from verify_second_case_central_root_height_from_marked_high_primes import principal_root


def orbit_sizes(p, side):
    unseen = set(product(range(p), repeat=3))
    sizes = Counter()
    while unseen:
        A,C,j = next(iter(unseen))
        translations = range(p) if side else (0,)
        orbit = {((u*A+b)%p,(u*C+b)%p,u*u*j%p)
                 for u in range(1,p) for b in translations}
        assert orbit <= unseen
        unseen -= orbit
        sizes[len(orbit)] += 1
    h = (p-1)//2
    expected = Counter()
    if side:
        expected.update({p:1,p*h:2,p*(p-1):p})
    else:
        expected.update({1:1,h:2,p-1:p*(p+1)})
    assert sizes == expected
    return sizes


def local_roots(p,ell):
    depth = 6
    mod = ell**depth
    w = ell
    T_hi = principal_root(1-w**p,p,ell,depth+p)
    V = p*((1-T_hi)//w**p) % mod
    assert V % ell == 1
    T = T_hi % mod
    Z = principal_root(V*pow(1-w,-1,mod)%mod,p,ell,depth)
    U = principal_root((T+w)*pow(1-w,-1,mod)%mod,p,ell,depth)
    m = principal_root(1-w,p,ell,depth)
    Droot = next(i for i in range(2,ell) if pow(i,p,ell)==1)
    Droot = pow(Droot,ell**(depth-1),mod)
    mu = [pow(Droot,i,mod) for i in range(p)]
    alpha0 = next(i for i in range(1,ell) if pow(i,p,ell)==p%ell)
    alpha = alpha0*principal_root(p*pow(alpha0,-p,mod)%mod,p,ell,depth) % mod
    D = 1
    for i in range(1,p):
        D = D*pow(1-mu[i]*w,i,mod) % mod
    A = principal_root(D,p,ell,depth)
    h = (p-1)//2
    total = 0
    for gamma,beta in ((p,1),(1,p)):
        seen = set()
        for i,k,j in product(range(p),repeat=3):
            e = mu[i]*(alpha if beta==p else 1) % mod
            s = mu[k]*(alpha if gamma==1 else 1) % mod
            n_over_w = Z*m*pow(s,-1,mod) % mod
            v = -e*U*m % mod
            raw = mu[j]*A % mod
            # w^{-p}(a+b)=(1-T)/w^p=V/p; a=1 and b=-T.
            assert pow(n_over_w,p,mod) == gamma*V*pow(p,-1,mod) % mod
            assert pow(v,p,mod) == beta*(-T-w) % mod
            # xw and r w^{p-1} have no poles left.
            X = m*pow(n_over_w,-1,mod) % mod
            R = pow(n_over_w,-p,mod)
            assert X == s*pow(Z,-1,mod) % mod
            assert R == pow(s,p,mod)*pow(V,-1,mod) % mod
            # Check the monic polynomial of G after scaling by w^{ph}.
            scaled_G = pow(R,h,mod)*raw % mod
            rhs = 1
            for t in range(1,p):
                rhs = rhs*pow(pow(X,p,mod)+(1-mu[t])*w*R,t,mod) % mod
            assert pow(scaled_G,p,mod)==rhs
            label = (-v*pow(m,-1,ell)%ell,
                     pow(n_over_w,-1,ell)*pow(m,1-p,ell)%ell,raw%ell)
            assert label == (e%ell,s%ell,mu[j]%ell)
            seen.add(label)
        assert len(seen)==p**3
        total += len(seen)
    return total


def bounds(p):
    L = p**10
    h = (p-1)//2
    J = (p-1)*(p+p*h)//2
    N = p**3*(L+1-J)
    assert N < p**14
    assert Fraction(L+p,p**4)/Fraction(N-1,p**3) <= Fraction(1,p**4)*(1+Fraction(2,p**7))
    assert Fraction(1,p**5)+Fraction(2,p**8) < Fraction(1,100*p**4)
    assert 5**(p-1) > 2**(p-1)*p**100


def check_weighted_labels(p, weights):
    # Fix the central chart A=1, then the ordinary side chart A-C=1.
    # The two fixed markers have trivial stabilizer in the corresponding group.
    for phase in product(range(p), repeat=len(weights)):
        for u in range(1, p):
            transformed = [(j * pow(u, k, p)) % p for k, j in zip(weights, phase)]
            for shift in (0, 1, p - 1):
                a = (u + shift) % p
                c = shift
                index = (a - c) % p
                normalized = tuple(j * pow(index, -k, p) % p
                                   for k, j in zip(weights, transformed))
                assert normalized == phase
    for u in range(1, p):
        for k in weights:
            for i in range(1, p):
                assert pow(i * pow(u, -1, p), k - 1, p) == (
                    pow(u, 1 - k, p) * pow(i, k - 1, p) % p)


def check_growing_dimension(p):
    # Compute the floor defining s without real logarithms.
    target = 5 ** (p - 1)
    denominator = 2 ** (p - 1)
    low, high = 0, p
    while high - low > 1:
        mid = (low + high) // 2
        if denominator * p ** (5 * mid + 20) <= target:
            low = mid
        else:
            high = mid
    s = low
    b = s - 6
    L = p ** (b + 8)
    degree = p ** (b + 2)
    J = (p - 1) * (p + b * p * ((p - 1) // 2)) // 2
    N = degree * (L + 1 - J)
    assert 1 <= b < p // 4 and 2 * J < L and N < p ** (2 * b + 10)
    assert Fraction(L + p, N - 1) * degree <= 1 + Fraction(2, p ** (b + 4))
    assert 5 * b + 29 < 5 * s + 20
    assert Fraction(1, p ** (b + 6)) + Fraction(2, p ** (b + 5)) < Fraction(1, 100 * degree * p)
    assert s - b - 3 == 3

    coarse = (5 * s + 6) // 3
    assert s + 4 <= coarse and 4 * (coarse + 1) < p - 1
    assert 3 * coarse + 13 <= 5 * s + 19
    assert 8 * p ** (5 * s + 19) + 2 < p ** (5 * s + 20)
    degree = p ** (s + 2)
    L = p ** (s + 6)
    J = (p - 1) * (p + s * p * ((p - 1) // 2)) // 2
    N = degree * (L + 1 - J)
    assert 170 * (J + p) < p ** 4
    assert Fraction(degree * (L + p), N - 1) < 1 + Fraction(1, 150 * degree)
    assert Fraction(1, p) + Fraction(1, 150) < Fraction(1, 100)
    # The final count has already removed the wild and archimedean factors.
    directions = (p + 1) * (p - 1 - Fraction(1, 100))
    sides = 2 * (p * (p - 1) - Fraction(1, 100))
    assert Fraction(16, 9) * (directions + sides) > 5 * p * p


def main():
    for p in (5,7,11,17):
        orbit_sizes(p,False)
        orbit_sizes(p,True)
    samples = sum(local_roots(p,ell) for p,ell in ((5,31),(7,43),(11,1013)))
    for p in (10000,10007,65537):
        bounds(p)
        check_growing_dimension(p)
    check_weighted_labels(7, (2, 4))
    check_weighted_labels(11, (2, 4, 6))
    print(f"{samples} simultaneous local branches checked at both kinds of sums.")
    print("Eight complete joint orbit decompositions and three dimension/height thresholds checked.")
    print("Multiweight character and phase transformations and three growing-dimension bounds checked.")


if __name__ == "__main__":
    main()
