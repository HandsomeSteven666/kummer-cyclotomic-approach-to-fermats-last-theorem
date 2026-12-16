"""Check the two marked cusp parameters for each prime-power jet and orbit."""

from fractions import Fraction
from math import gcd, isqrt, lcm, prod

from sympy import Matrix, isprime, primitive_root


def series_power(a, power):
    """Solve a*b' = power*a'*b with unit constant coefficient."""
    b = [Fraction(1)]
    for k in range(1, len(a)):
        b.append(sum(((power+1)*i-k)*a[i]*b[k-i] for i in range(1, k+1))/k)
    return b


def branch_series(p, degree):
    exp = Fraction(1, p)
    f = [Fraction(0)]*(degree+p+1)
    f[0] = 1
    for k in range(1, (degree+p)//p+1):
        f[k*p] = (k-1-exp)*f[(k-1)*p]/k
    q_inner, l_inner = [], []
    for k in range(degree+1):
        q_inner.append((q_inner[-1] if k else 0)+f[k]+int(k == 1))
        l_inner.append((l_inner[-1] if k else 0)-p*f[k+p])
    Q, L = series_power(q_inner, exp), series_power(l_inner, exp)
    for i in range(degree+1):
        for a in (Q[i], L[i]):
            assert p**(2*i) % a.denominator == 0
    return Q, L


def residue(a, modulus):
    return a.numerator*pow(a.denominator, -1, modulus) % modulus


def eval_at_uniformizer(coefficients, q, degree):
    modulus = q**degree
    return sum(residue(a, modulus)*q**i for i, a in enumerate(coefficients[:degree])) % modulus


def hensel_p_root(value, root, p, q, degree):
    modulus = q
    for _ in range(1, degree):
        index = ((value-pow(root, p, modulus*q))//modulus
                 * pow(p*pow(root, p-1, q), -1, q) % q)
        root += index*modulus
        modulus *= q
    return root


def local_jets(p, degree):
    q = next(q for q in range(1+p, 200000, p) if isprime(q)
             and pow(p, (q-1)//p, q) == 1)
    modulus = q**degree
    g = int(primitive_root(q))
    z = hensel_p_root(1, pow(g, (q-1)//p,q), p, q, degree)
    y0 = hensel_p_root(p, next(y for y in range(1,q) if pow(y,p,q) == p % q), p, q, degree)
    Q, L = branch_series(p, 3*p+3)
    q_value, l_value = (eval_at_uniformizer(B, q, degree) for B in (Q,L))
    a = pow(1-q, -1, modulus)  # M=1 and t=q
    c = -q*a % modulus
    f = hensel_p_root(1-q**p, 1, p, q, degree)
    b = -a*f % modulus
    assert sum(pow(x,p,modulus) for x in (a,b,c)) % modulus == 0
    counts = {}
    for ordinary in (False, True):
        for i in range(p):
            for j in range(p):
                alpha = pow(z,i,modulus)*(y0 if ordinary else 1) % modulus
                beta = pow(z,j,modulus)*(pow(y0,-1,modulus) if ordinary else 1) % modulus
                B, N = alpha*q_value % modulus, beta*q*l_value % modulus
                assert (pow(B,p,modulus)+(p if ordinary else 1)*(b+c)) % modulus == 0
                assert (pow(N,p,modulus)-(1 if ordinary else p)*(a+b)) % modulus == 0
                assert B % q == alpha % q and (N//q) % q == beta % q
                if ordinary:
                    key = ("ordinary", int((i+j) % p != 0))
                    assert ((B*(N//q)) % q == 1) == (key[1] == 0)
                elif i == j == 0:
                    key = ("central", "zero")
                else:
                    key = ("central", (j*pow(i,-1,p)) % p if i else p)
                counts[key] = counts.get(key, 0)+1
    assert counts["ordinary", 0] == p and counts["ordinary", 1] == p*(p-1)
    assert counts["central", "zero"] == 1
    assert all(counts["central", i] == p-1 for i in range(p+1))
    return 2*p*p


def wild_jets(p, H, degree):
    t = p**H
    modulus = p**degree
    # The coefficient bound p^(2i) guarantees exact truncation after i=degree.
    Q, L = branch_series(p, degree)
    Q, L = (sum(residue(a*t**i, modulus) for i, a in enumerate(series)) % modulus
            for series in (Q,L))
    a = pow(1-t,-1,modulus)
    c = -a*t % modulus
    # Recover b from the actual side root, then check all defining identities.
    b = (-c-pow(Q,p,modulus)) % modulus
    assert (pow(t*L,p,modulus)-p*(a+b)) % modulus == 0
    assert sum(pow(x,p,modulus) for x in (a,b,c)) % modulus == 0
    assert gcd(L,p) == gcd(Q,p) == 1


def sample_interpolation():
    # One full nonzero orbit [1:2]. Compare coefficient constraints over Q
    # with direct evaluations at every marking above the same rational prime.
    p, degree, order = 5, 5, 3
    q = 11
    Q, L = branch_series(p, order)
    mons = [(i,j) for i in range(degree+1) for j in range(degree+1-i)]
    rows = [[Fraction(0)]*len(mons) for _ in range((p-1)*order)]
    for col,(i,j) in enumerate(mons):
        u = series_power(Q, i)
        v = series_power(L, j)
        power = (i+2*j) % p
        for k in range(j,order):
            val = sum(u[a]*v[k-j-a] for a in range(k-j+1))
            for h in range(p-1):
                rows[(p-1)*k+h][col] = val*(int(h == power)-int(power == p-1))
    vectors = Matrix(rows).nullspace()
    modulus = q**order
    z = hensel_p_root(1,pow(2,(q-1)//p,q),p,q,order)
    Qq, Lq = (eval_at_uniformizer(x,q,order) for x in (Q,L))
    for vec in vectors:
        den = lcm(*(int(c.q) for c in vec))
        coeffs = [int(c*den) for c in vec]
        def value(i,j):
            U, V = pow(z,i,modulus)*Qq, pow(z,j,modulus)*q*Lq
            return sum(c*pow(U,a,modulus)*pow(V,b,modulus)
                       for c,(a,b) in zip(coeffs,mons)) % modulus
        assert all(value(k,2*k) == 0 for k in range(1,p))
        if any(value(k,3*k) for k in range(1,p)):
            print("exact rational interpolation:", len(mons), "monomials,",
                  len(rows), "rows, selected orbit distinguished")
            return
    raise AssertionError("selected interpolation kept all other slopes")


def trial_prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n)+1))


def lucas_prime_or_composite(n, distinct_factors):
    """A Lucas certificate for a prime, or a Fermat/Miller witness for a composite."""
    if n == 2:
        return True
    if n % 2 == 0:
        return False
    odd = n-1
    while odd % 2 == 0:
        odd //= 2
    for a in range(2, min(n,1000)):
        if gcd(a,n) != 1 or pow(a,n-1,n) != 1:
            return False
        if all(pow(a,(n-1)//r,n)!=1 for r in distinct_factors):
            # The multiplicative group modulo n has an element of order n-1.
            return True
        z = pow(a,odd,n)
        while z not in (1,n-1):
            z2 = z*z % n
            if z2 == 1:
                return False
            z = z2
    raise AssertionError(f"No primality or compositeness certificate for {n}")


def forced_primes(p, factorization):
    assert prod(q**e for q,e in factorization.items()) == p-1
    assert all(trial_prime(q) for q in factorization)
    assert lucas_prime_or_composite(p, factorization)
    divisors = [1]
    for r,e in factorization.items():
        divisors = [d*r**j for d in divisors for j in range(e+1)]
    forced = []
    for d in sorted(divisors):
        q = d+1
        if q == 2 or q == p or pow(p,d//2,q) != q-1:
            continue
        if lucas_prime_or_composite(q,[r for r in factorization if d % r == 0]):
            forced.append(q)
    return forced


def square_tests():
    for p in (11,13,17,19,37,59,67,157):
        for a in range(8):
            for b in range(8):
                for c in range(8):
                    if sum(t%2 for t in (a,b,c)) != 2:
                        continue
                    if sum(pow(t,p,8) for t in (a,b,c)) % 8:
                        continue
                    V = (pow(a,2*p,8)+pow(a*b,p,8)+pow(b,2*p,8)) % 8
                    assert V == 1
                    powers = {pow(t,2*p,8) for t in range(8)}
                    if all(x%8 in powers for x in (1+b*c,1+c*a,p*(1+a*b))):
                        assert 0 in (a,b,c)
                        assert c == 0 or p%8 == 1
    big_p = 26315271553053477373
    primes = forced_primes(big_p, {2:2,3:1,7:1,17:1,41:1,59:1,743:1,8011:1,1279877:1})
    assert len(primes)==39 and primes[-1] == (big_p-1)//2+1
    assert len(str(8*prod(primes))) == 270
    print("Forced odd primes:", len(primes), "; digits of the forced factor:", len(str(8*prod(primes))))
    assert forced_primes(37,{2:2,3:2}) == [5,13,19]
    assert forced_primes(157,{2:2,3:1,13:1}) == [5,7,53,79]


def three_marked_jets(p):
    degree = 2*p+2
    base = [Fraction(0)]*(degree+1)
    base[0],base[p],base[2*p] = 1,-1,1
    # Keep nonconstant coefficients rational before the series recurrence.
    root = series_power(list(map(Fraction,base)),Fraction(1,p))
    J = [sum((k-i+1)*root[i] for i in range(k+1)) for k in range(degree+1)]
    assert all(p**(2*i)%z.denominator == 0 for i,z in enumerate(J))
    count = 0
    for deep in (False,True):
        q = next(q for q in range(1+2*p, 100000, 2*p) if isprime(q) and ((q-1)%(p*p)==0)==deep)
        mod = q**degree
        g = int(primitive_root(q))
        z = hensel_p_root(1,pow(g,(q-1)//p,q),p,q,degree)
        t = q
        a = pow(1-t,-1,mod)
        f = hensel_p_root(1-t**p,1,p,q,degree)
        b,c = -a*f,-a*t
        W = eval_at_uniformizer(J,q,degree)
        V = (pow(a,2*p,mod)+pow(a*b,p,mod)+pow(b,2*p,mod))%mod
        nonzero_directions = set()
        for k in range(p):
            D = W*pow(z,k,mod)%mod
            assert pow(D,p,mod) == V
            assert D*pow(a,-2,q)%q == pow(z,k,q)
            admits_even_root = pow((D+b*c)%q,(q-1)//(2*p),q)==1
            assert admits_even_root == (k==0 or deep)
            for i in range(p):
                for j in range(p):
                    triple=(i,j,k)
                    if any(triple):
                        scale=pow(next(x for x in triple if x),-1,p)
                        nonzero_directions.add(tuple(x*scale%p for x in triple))
                    count += 1
        assert len(nonzero_directions)==p*p+p+1
        assert sum(k!=0 for _,_,k in nonzero_directions)==p*p
    return count


if __name__ == "__main__":
    print("labeled tame jets:", sum(local_jets(p, 2*p+3) for p in (5,7,11,13,17)))
    for p in (5,7,11,13):
        for H in (3,4):
            wild_jets(p,H,4*p+5)
    print("wild root identities:", 8)
    sample_interpolation()
    square_tests()
    print("Three-marker jets over both congruence classes:",
          sum(three_marked_jets(p) for p in (5,7,11,13)))
