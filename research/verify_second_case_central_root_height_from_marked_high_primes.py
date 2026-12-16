"""Independent finite precision checks for the two phases of the high factor."""

from itertools import product
from math import gcd, isqrt, prod

import mpmath as mp
from flint import nmod_mat
from sympy import Poly, Symbol, cyclotomic_poly, divisors, isprime, primitive_root, primerange


def valuation(x, ell):
    if not x:
        raise ValueError("increase precision to see the valuation")
    w = 0
    while x % ell == 0:
        x //= ell
        w += 1
    return w


def principal_root(u, p, ell, precision):
    """The root congruent to 1 mod ell, using one extra input digit at ell=p."""
    assert (u - 1) % ell == 0
    root, ell_power = 1, ell
    for _ in range(1, precision):
        precision_step = ell_power * (ell if ell == p else 1)
        modulus = ell * precision_step
        error = (u - pow(root, p, modulus)) % modulus
        assert error % precision_step == 0
        derivative = pow(root, p-1, ell) * (1 if p == ell else p)
        root += (error // precision_step * pow(derivative, -1, ell) % ell) * ell_power
        ell_power *= ell
    assert (pow(root, p, ell_power)-u) % ell_power == 0
    return root


def root_labels(p, ell, precision):
    if (ell-1) % p:
        return [1]
    modulus = ell**precision
    z = next(pow(i, (ell-1)//p, ell) for i in range(2, ell)
             if pow(i, (ell-1)//p, ell) != 1)
    z = pow(z, ell**(precision-1), modulus)
    assert pow(z, p, modulus) == 1
    return [pow(z, i, modulus) for i in range(p)]


def check_tame(p, ell, w):
    precision = 5*w + 8
    modulus, t = ell**precision, ell**w
    z = principal_root(1+t**p, p, ell, precision)
    average = sum(pow(z, k, modulus) for k in range(p)) * pow(p, -1, modulus) % modulus
    u = principal_root(average, p, ell, precision)
    m = principal_root(1+t, p, ell, precision)
    v0 = principal_root(z-t, p, ell, precision)
    labels = root_labels(p, ell, precision)
    M = (p-1)*(2*p-1)//3
    for eps, rho in product(labels, repeat=2):
        v, R = -eps*v0 % modulus, rho*u % modulus
        n = -t*pow(R, -1, modulus) % modulus
        assert (1 + pow(-z, p, modulus) + pow(t, p, modulus)) % modulus == 0
        assert pow(n, p, modulus) == p*(1-z) % modulus
        assert pow(v, p, modulus) == (-z+t) % modulus
        assert pow(R, p, modulus) == average
        L = (p*(m+v)+2*n) % modulus
        if eps != 1:
            assert valuation(L, ell) == 0
            continue
        assert (m+v) % t == 0
        remaining = modulus//t
        T = p*((m+v)//t)*pow(n//t, -1, remaining) % remaining
        error = (T+2*rho+rho*M*pow(p, -2, remaining)*t*t) % remaining
        assert error % ell**(4*w) == 0
        if rho != 1:
            assert valuation(L, ell) == w and valuation(T+2*rho, ell) == 2*w
            phi = sum(pow(T,k,remaining)*pow(-2,p-1-k,remaining)
                      for k in range(p)) % remaining
            assert valuation(phi, ell) == 2*w
        else:
            vM = valuation(M, ell)
            assert L % ell**(3*w+min(vM,2*w)) == 0
            if vM < 2*w:
                assert valuation(L,ell) == 3*w+vM
            if ell == 2:
                assert valuation(T,2) == 1
    return len(labels)**2


def check_wild(p, h):
    t = p**h
    precision = 5*h + 8
    high_mod = p**(precision+3)
    z = principal_root(1+t**p, p, p, precision+3)
    numerator = sum(pow(z, k, high_mod) for k in range(p))
    assert numerator % p == 0
    u = principal_root(numerator//p, p, p, precision)
    m = principal_root(1+t, p, p, precision)
    v = -principal_root(z-t, p, p, precision)
    modulus = p**precision
    n = -t*pow(u, -1, modulus) % modulus
    L = (p*(m+v)+2*n) % modulus
    assert valuation(L,p) == 3*h-2
    T = ((p*(m+v))//t) * pow(n//t, -1, modulus//t) % (modulus//t)
    M = (p-1)*(2*p-1)//3
    relative_precision = 2*h+1 if p >= 7 else 2*h-1
    assert (T+2+M*(t//p)**2) % p**relative_precision == 0


def check_archimedean():
    mp.mp.dps = 130
    def root(x, p):
        return mp.sign(x)*abs(x)**(mp.mpf(1)/p)
    count = 0
    for p in (5, 7, 11, 37):
        for x in [mp.mpf(i)/16 for i in range(17)] + [mp.mpf(i)/7 for i in range(8,70)]:
            y = root(1-x**p, p)
            T = p*(root(x-1,p)+root(y-1,p))/root(p*(x+y),p)
            assert 0 < abs(T) < 3*p
            t = 1/max(abs(x), abs(y))
            if t <= mp.mpf(1)/2:
                assert abs(T+2) <= 20*t*t
            count += 1
    return count


def normalized_pair_example(p, ell, w):
    # Prescribe the quadratic contact in an integral pair and evaluate its
    # normalized cyclotomic integer directly at ell.
    precision = 4*w + 2
    modulus = ell**precision
    rho = root_labels(p,ell,precision)[1]
    M = (p-1)*(2*p-1)//3
    X = (-2*rho - rho*M*pow(p,-2,modulus)*ell**(2*w)) % modulus
    # CRT arranges the independent wild depth 2h-2 with h=3.
    wild_modulus = p**5
    X += modulus*((-2+p**4-X)*pow(modulus,-1,wild_modulus) % wild_modulus)
    if X % 2 == 0:
        X += modulus*wild_modulus
    Y = -2
    homog = sum(X**(p-1-i)*Y**i for i in range(p))
    assert valuation(homog,p) == 1
    assert valuation(homog//p,ell) == 2*w and valuation(X-Y,p) == 4
    return X, Y, len(str(homog//p))


def fixed_norm(p):
    x = Symbol("x")
    minimal = Poly(cyclotomic_poly(p*p, x), x)
    expression = Poly(p**(p-1)*(1-x)**(p-1) + 2**p*cyclotomic_poly(p,x), x)
    resultant = int(minimal.resultant(expression))
    square, remainder = divmod(resultant,p**(p-1))
    E = isqrt(square)
    assert remainder == 0 and E*E == square and gcd(E, 2*p) == 1
    return E


def check_fixed_norm():
    from verify_second_case_central_derivative_circular_unit import classify

    E = fixed_norm(5)
    assert E == 3567296768307675226030362433249 and E % 25 == 24
    # A factor f>sqrt(n) of n-1 and an order witness prove primality
    # inductively: each prime divisor s of n is 1 mod f, hence s>sqrt(n).
    chain = [2236758707, 11125637808619, 1734309013163866664953, E]
    assert all(chain[0] % i for i in range(2, isqrt(chain[0])+1))
    for f,n in zip(chain,chain[1:]):
        assert f*f > n and (n-1) % f == 0
        assert pow(2,n-1,n) == 1 and gcd(pow(2,(n-1)//f,n)-1,n) == 1
    print(f"p=5: fixed norm {E} certified prime and -1 mod 25.")

    for p,q,expected,match in ((11,7019, [999,5129], False),
                               (19,20939,[1906,3878], True)):
        assert all(q % i for i in range(2,isqrt(q)+1))
        E = fixed_norm(p)
        assert valuation(E,q) == 1 and (q-1) % (p*p) == 0
        z, _, _, both = classify(p,q,full_check=True)
        roots = [t for t in range(2,q) if pow(t,p*p,q) == 1 and pow(t,p,q) != 1
                 and (p**(p-1)*pow(1-t,p,q) + 2**p*(1-pow(t,p,q))) % q == 0]
        assert roots == expected
        for t in roots:
            marked = next(j for j in range(1,p) if pow(z,j,q) == pow(t,p,q))
            assert (marked in both) == match
        print(f"p={p}, q={q}: fixed norm valuation 1; roots {roots}; "
              f"central derivative passes={match}.")


def fixed_target(p, q):
    L = pow(p, p-1, q)
    return (2*pow(L,p,q) - pow(L+2,p,q)) % q


def check_wild_unitary_divisors():
    examples = {
        37: ([(2,1), (3,1), (73,1)], [1]),
        1093: ([(2,1), (5,1), (7,1), (13,1), (19,1), (23,1)], [1,2]),
        3511: ([(3,2), (5,1), (7,1), (13,1), (17,1), (59,1)], [1]),
        10000000000001293: ([(2,1), (5,1), (31,1), (47,1), (229,1),
                             (2497604797,1), (4000000000000517,1)], [1]),
    }
    for p, (factors, expected) in examples.items():
        assert p < 2**64 and isprime(p)
        assert all(isprime(r) for r, _ in factors)
        powers = [r**w for r,w in factors]
        assert prod(powers) == (p-1)*(2*p-1)//6
        candidates = sorted(prod(choices) for choices in product(*[(1,s) for s in powers]))
        assert [d for d in candidates if pow(d,p-1,p*p)==1] == expected
        print(f"p={p}: all {len(candidates)} complete divisors tested, surviving {expected}")
    p = max(examples)
    q = 4*p+1
    assert isprime(q) and q < 2**64 and pow(2,p-1,p*p) != 1
    iota = pow(2,p,q)
    subgroup = {1,q-1,iota,q-iota}
    assert len(subgroup)==4 and iota*iota % q == q-1
    assert all((-1-a) % q not in subgroup for a in subgroup)
    K0 = fixed_target(p,q)
    assert K0 == 13418306352114257 and pow(K0,4,q) == 2039352450700729


def check_simultaneous_support():
    multipliers = {
        1093: (4,16,40,70,82,106,124,154,166,190,262,280,304,334,346,352,
               400,406,424,460,490,502,562,586,592,634,640,670,736,754),
        3511: (10,22,46,70,76,106,136,160,172,190,226,262,268,316,340,358,
               382,448,538,550,592,622,682,736,748,778,850,856,862,868,952),
    }
    for p, values in multipliers.items():
        denominators = {d+1 for d in divisors(p-1) if isprime(d+1)}
        primes = sorted(set(primerange(2,102)) | denominators)
        assert p in primes and len(primes)+1 == len(values)
        assert [s for s in primes if s!=p and pow(s,p-1,p*p)==1] == [2]
        rows = []
        for k in values:
            q = k*p+1
            assert isprime(q) and k % p != 0
            generator = int(primitive_root(q))
            H = {pow(generator,p*j,q) for j in range(k)}
            assert len(H) == k and all((-1-y) % q not in H for y in H)
            K0 = fixed_target(p,q)
            assert K0 and pow(2,k,q) != 1
            zeta = pow(generator,k,q)
            logs = {pow(zeta,j,q): j for j in range(p)}
            rows.append([logs[pow(s,k,q)] for s in primes + [K0]])
        rank = nmod_mat(rows,p).rank()
        assert rank == len(primes)+1
        print(f"p={p}: {len(primes)} support columns; joint rank with K0 is {rank}")


def check_denominator_marks():
    count = 0
    for p in (7,11,13,37):
        q = next(k*p*p+1 for k in range(2,300,2) if isprime(k*p*p+1))
        read_power = (q-1)//p
        zeta = pow(int(primitive_root(q)),read_power,q)
        C = (p-1)*(2*p-1)//6
        h = (3*p+1)//2
        for kappa, J, index in product((1,2), (1,C), range(1,p)):
            eps = pow(zeta,index,q)
            rho = pow(eps,index,q)
            A = pow(J,(p-1)//2,q)
            scale = kappa*pow(2,-1,q) % q
            # pX=1 and A^2 J is a pth power in these synthetic residue data.
            m = A*pow(scale*(1-eps)*pow(p,2-h,q),-1,q) % q
            v, R = -eps*m % q, rho*pow(m,p-1,q) % q
            X = scale*pow(p,1-h,q)*(m+v)*pow(A,-1,q) % q
            assert p*X % q == 1
            H_minus = scale*(m-v) % q
            delta = -pow(2*pow(kappa,-1,q),p,q)*pow(X,p*p,q) % q
            V = delta*pow(H_minus,-2,q) % q
            target_R = p**3*scale**2*J*(1-eps)**2
            target_V = p**3*J*(1-eps)**2*pow(1+eps,-2,q)
            assert pow(R*R,read_power,q)==pow(target_R,read_power,q)
            assert pow(V,read_power,q)==pow(target_V,read_power,q)
            count += 1
    print(f"denominator unit identities: {count} marked finite-field examples")


def check_external_fourth_digit():
    for p, K, D4, E2 in ((1093,2,862377689684,606), (3511,1,127461765475467,3409)):
        e, mod = p-1, p**4
        omega = pow(2,e,mod)
        assert valuation(omega-1,p)==2
        assert D4 == (1+(1+p)*(omega-1)) % mod
        assert pow(2*D4,e,mod)==1 and valuation(D4-omega,p)==3
        assert D4*pow(omega,-p-1,mod) % mod == 1
        external = pow(K,e,p**3)*pow(2,-2*e,p**3) % p**3
        assert external == 1+E2*p*p
        assert pow(1+E2*p,p,p**3)==external and 0 < E2 < p
        print(f"p={p}: D mod p^4 is {D4}; external prime digit is {E2}")


def main():
    checked = 0
    for p, ell in ((5,2),(5,3),(7,2),(11,7),(17,2),(19,3),(41,3),
                   (109,3),(257,2),(1093,7)):
        offset = valuation((p-1)*(2*p-1)//6,ell)
        for w in (1,2,3):
            expected = 5 if (p,ell,w) == (5,2,1) else 2*w+offset
            # Divide by 2t only after comparing the unreduced numerator.
            precision = expected + w + (ell == 2) + 2
            modulus = ell**precision
            units = range(1,128,2) if (p,ell,w) == (5,2,1) else range(1,9)
            for unit in units:
                if unit % ell == 0:
                    continue
                t = unit*ell**w
                z = principal_root(1+pow(t,p,modulus),p,ell,precision)
                m = principal_root(1+t,p,ell,precision)
                v = -principal_root(z-t,p,ell,precision)
                average = sum(pow(z,j,modulus) for j in range(p))*pow(p,-1,modulus)
                u = principal_root(average,p,ell,precision)
                numerator = (p*u*(m+v)-2*t) % modulus
                assert valuation(numerator,ell) == expected+w+(ell == 2)
                if (p,ell,w) == (5,2,1):
                    assert numerator % 256 == 128
                checked += 1
    print("Exact multiplicities on the trivial branch:", checked)
    cases = 0
    for p, ell in ((5,2),(5,3),(7,2),(7,3),(7,5),(11,2),(17,2),
                   (5,11),(5,31),(7,29),(11,23),(13,53)):
        for w in (1,2,3):
            cases += check_tame(p,ell,w)
    print("tame labelled cases:", cases)
    for p,h in product((5,7,11,17,37), (3,4,5)):
        check_wild(p,h)
    print("wild cases: 15; real cases:", check_archimedean())
    for p,ell in ((5,11),(7,29),(11,23)):
        X,Y,digits = normalized_pair_example(p,ell,2)
        print(f"p={p}, ell={ell}, (X,Y)=({X},{Y}), "
              f"central integer has {digits} digits and exact ell-valuation 4")
    check_fixed_norm()
    check_wild_unitary_divisors()
    check_simultaneous_support()
    check_denominator_marks()
    check_external_fourth_digit()


if __name__ == "__main__":
    main()
