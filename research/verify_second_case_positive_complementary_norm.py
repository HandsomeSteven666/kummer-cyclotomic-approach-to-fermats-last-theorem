"""Exact checks for the sign-normalized complementary norm and its two markings."""
from math import gcd
from sympy import factorint, isprime, legendre_symbol, primerange, primitive_root


def constants(p, modulus):
    e = p-1
    L = pow(p, e, modulus)
    y = pow(2, e, modulus)
    return ((2*pow(L, p, modulus)-pow(L+2, p, modulus)) % modulus,
            (2*pow(y, p, modulus)-pow(y+1, p, modulus)) % modulus)


def fermat_digit(a, p):
    return (pow(a, p-1, p*p)-1)//p


def check_wild(p):
    b = 1
    while pow(2, p-1, p**(b+1)) == 1:
        b += 1
    _, k1 = constants(p, p**(b+2))
    assert k1 % p**b == 0 and k1 % p**(b+1)
    return b, fermat_digit(k1//p**b, p)


def hensel_pth(delta, p, q, initial, precision):
    root, depth = initial, 1
    assert pow(root, p, q) == delta % q
    while depth < precision:
        depth = min(2*depth, precision)
        modulus = q**depth
        difference = pow(root, p, modulus) - delta
        derivative = p*pow(root, p-1, modulus)
        root = (root - difference*pow(derivative, -1, modulus)) % modulus
    assert pow(root, p, q**precision) == delta % q**precision
    return root


def order_at(a, q):
    assert a
    k = 0
    while a % q == 0:
        k += 1
        a //= q
    return k


def check_denominator_marks(p, q):
    gen = pow(int(primitive_root(q)), (q-1)//p, q)
    for w in (1, 2):
        precision = p*p*w+1
        modulus = q**precision
        for kappa in (1, 2):
            T = (p*kappa)**(p-1)*q**(p*w)
            S = T + (2//kappa)
            delta = (2*pow(T, p, modulus)-pow(S, p, modulus)) % modulus
            for i in range(p):
                z = hensel_pth(delta, p, q, -S*pow(gen, i, q), precision)
                cycl = sum(pow(S, p-1-j, modulus)*pow(-z, j, modulus)
                           for j in range(p)) % modulus
                assert order_at((S+z) % modulus, q) == (0 if i else p*p*w)
                assert order_at(cycl, q) == (p*p*w if i else 0)


def check_witness(p, q, t, expected_d, expected):
    assert isprime(q) and (q-1) % p == 0
    L = pow(p, p-1, q)
    a, b = pow(1+t, p, q), pow(1-t, p, q)
    m, n, s = (L+a-b) % q, (L-a+b) % q, (L+a+b) % q
    assert (pow(m, p, q)+pow(n, p, q)-pow(s, p, q)) % q == 0 and m*n*s % q
    da, db = p*pow(1+t, p-1, q), -p*pow(1-t, p-1, q)
    d = p*((da-db)*(pow(m, p-1, q)-pow(n, p-1, q))-(da+db)*pow(s, p-1, q)) % q
    assert d == expected_d and d
    assert pow(constants(p, q)[0], (q-1)//p, q) == expected and expected not in (0, 1)


def check_input_congruences():
    # Local/numerical inputs check the identities, without assuming a global Fermat point.
    count = 0
    for p in primerange(5, 60):
        e = p-1
        for kappa in (1, 2):
            for h in (3, 4):
                for D in (1, 2*p+1, 2*p*p+1):
                    Y = kappa*D
                    X = Y+2*p**(2*h-2) if kappa == 1 else Y+p**(2*h-2)
                    if gcd(X,Y) != 1:
                        continue
                    T = (p*kappa)**e*D**p
                    S = T+(2//kappa)*X**p
                    assert S % 2 == 1 and gcd(S,T) == 1
                    modulus = p**min(e, 2*h-1)
                    Lambda = pow(2, e, modulus)*pow(kappa, e*e, modulus)
                    assert pow(S, e, modulus) == Lambda*pow(D, p*e, modulus) % modulus
                    delta_mod_p = (2*pow(T,p,p)-pow(S,p,p)) % p
                    assert delta_mod_p == -2 % p
                    assert legendre_symbol(delta_mod_p,p) == legendre_symbol(-2,p)
                    count += 1
    return count


def check_primitive_support(p):
    w = 2**(p-1)-1
    k1 = 2*(w+1)**p-(w+2)**p
    assert k1 % w == 0 and (k1//w-(p-2)) % w == 0
    if p == 5:
        assert 10**5 < k1//5 < 11**5
        return
    r = next(int(r) for r in factorint(w) if p*(p-2) % r != 0)
    assert 0 < order_at(k1,r) == order_at(w,r) < p


def forced_prime_data(p, k):
    """Return the residue tests at a shallow auxiliary prime kp+1."""
    q = k*p + 1
    if k % p == 0 or not isprime(q):
        return None
    generator = pow(int(primitive_root(q)), p, q)
    powers = {pow(generator, i, q) for i in range(k)}
    assert len(powers) == k
    if any((-1-u) % q in powers for u in powers):
        return None
    value = constants(p, q)[0]
    if not value or value in powers:
        return None
    def possible_marks(kappa):
        factor = kappa*pow(p, -1, q)
        return {mark for u in powers if pow(mark := (1-factor*u) % q, p, q) == 1}
    return value, pow(value,k,q), pow(2,k,q), possible_marks(1), possible_marks(2)


def check_forced_primes():
    from math import prod
    for p, k, expected, odd_k, digits in (
        (1093, 40, (10311,20878,5332),
         [16,40,70,262,304,334,406,424,490,502,586], 68016),
        (3511, 70, (141984,178830,245708),
         [10,70,136,160,172,226,262,316,550], 193750),
    ):
        data = forced_prime_data(p, k)
        assert data[:3] == expected and data[3:] == (set(),set())
        marks = [j for j in range(2,601,2)
                 if (row := forced_prime_data(p,j)) is not None and not row[4]]
        assert marks == odd_k
        product = prod(j*p+1 for j in marks)
        assert (2*p)**(p-2)*product**p > 10**digits
        print("Forced denominator marks:", p, len(marks), "and D > 10^", digits)


def check_fixed_exponents():
    from flint import fmpq
    for p, expected in ((1093,[]),(3511,[1416,1724])):
        assert isprime(p) and pow(2,p-1,p*p) == 1
        indices = list(range(2,p-1,2))
        exact = [k for k in indices if int(fmpq.bernoulli(k).p) % p == 0]
        sums = [0 for _ in indices]
        modulus = p*p
        for j in range(1,p):
            square = j*j % modulus
            term = square
            for i in range(len(indices)):
                sums[i] += term
                term = term*square % modulus
        assert exact == [k for k,s in zip(indices,sums) if s % modulus == 0] == expected
    p, d, q = 3511, 70, 245771
    assert q == d*p+1 and q < p*p-p and isprime(q) and pow(2,d,q) != 1
    w = pow(2,d//2,q)
    for k, expected, end in ((1416,98577,34723),(1724,197131,115809)):
        value, independent, shift = 1, 1, 0
        for j in range(1,(p+1)//2):
            z = pow(w,j,q)
            value = value*pow((z-pow(z,-1,q)) % q, pow(j,p-1-k,q-1),q) % q
            digit = pow(j,p-1-k,p)
            independent = independent*pow((z*z-1) % q, digit,q) % q
            shift = (shift+j*digit) % p
        assert value == expected and pow(value,d,q) == end != 1
        assert pow(independent,d,q)*pow(w,-d*shift,q) % q == end
    print("All Bernoulli indices and both LLV products for the two fixed exponents verified.")


def check_complementary_unit(p,k):
    q = k*p+1
    assert isprime(q)
    z = pow(int(primitive_root(q)),k,q)
    classes = set()
    epsilon = 1
    for _ in range((p-1)//2):
        epsilon = epsilon*z % q
        unit = 4*epsilon*pow((1+epsilon)**2,-1,q) % q
        assert unit == 4*pow(epsilon,-1,q)*pow((1+pow(epsilon,-1,q))**2,-1,q) % q
        classes.add(pow(unit,k,q))
    assert 1 not in classes
    K0 = constants(p,q)[0]
    L = pow(p,p-1,q)
    if k == 4:
        assert L == q-4 and K0 == (2+pow(2,p,q)) % q
    if k == 2 and p % 4 == 3:
        assert L == 2 and K0 == 1 and pow((L+2)//2,k,q) != 1
    else:
        assert forced_prime_data(p,k) is not None
    return len(classes)


def check_common_prime(p, q, u, t, zeta):
    assert isprime(q) and (q-1) % (p*p) == 0
    exponent = (q-1)//p
    assert pow(p,exponent,q) == 1 and pow(zeta,p,q) == 1 and zeta != 1
    assert all(pow(1+pow(zeta,i,q),exponent,q) != pow(4,exponent,q) for i in range(p))
    L = pow(p,p-1,q)
    odd = 2*pow(u,p,q)
    assert (pow(L+odd,p,q)+pow(L-odd,p,q)-pow(L,p,q)) % q == 0
    du = 2*p*p*pow(u,p-1,q)*(pow(L+odd,p-1,q)-pow(L-odd,p-1,q)) % q
    assert du and (L**2-odd**2) % q
    a,b = pow(1+t,p,q),pow(1-t,p,q)
    m,n,s = L+a-b,L-a+b,L+a+b
    d = p*p*((pow(1+t,p-1,q)+pow(1-t,p-1,q))*(pow(m,p-1,q)-pow(n,p-1,q))
              -(pow(1+t,p-1,q)-pow(1-t,p-1,q))*pow(s,p-1,q)) % q
    k0,k1 = constants(p,q)
    check_witness(p,q,t,d,pow(k0,exponent,q))
    assert pow(k1,exponent,q) not in (0,1)
    print("Common numerator, true-cofactor and coordinate mark:", p, q)


if __name__ == "__main__":
    assert [fermat_digit(3,p) for p in (1093,3511)] == [312,7]
    for p in (5,7,11,17):
        for depth in (1,2):
            exponent = p**depth
            modulus = p**(3*depth)
            # Two roots in the same class at depth 2t give the digit in (21).
            for root in (1,2,3):
                for delta in (-2,1,2):
                    other = 2*root+delta*p**(2*depth)
                    ratio = pow(other,exponent,modulus)*pow(root,-exponent,modulus)
                    assert (ratio-pow(2,exponent,modulus)) % modulus == 0
            for a,b in ((1,2*p-1),(3,2*p-3)):
                assert (a+b) % p == 0
                # Phi_{p^t} for opposite roots is a p-unit, coprime to the old level.
                old_a, old_b = a**(exponent//p),b**(exponent//p)
                factor = (old_a**p-old_b**p)//(old_a-old_b)
                assert factor % p and gcd(factor,old_a-old_b) == 1
    check_forced_primes()
    check_fixed_exponents()
    for p in primerange(5,1000):
        for k in (2,4):
            if isprime(k*p+1):
                check_complementary_unit(p,k)
    assert [check_complementary_unit(p,k) for p,k in ((37,4),(1093,4),(3511,10))] == [17,481,1454]
    print("Complementary unit readings at forced primes, including all prime pairs below p=1000.")
    print("Normalized norm, quadratic sign and wild input identities:", check_input_congruences())
    for p, q in ((5,11),(7,29),(11,23)):
        check_denominator_marks(p,q)
    print("Both exact denominator multiplicities, for every root-of-unity label: p=5,7,11")
    for p in primerange(5,101):
        check_primitive_support(p)
    assert check_wild(37) == (1,5)
    for example in ((5,96401,93228,87959,14725), (7,525379,508591,325940,85799),
                    (37,3885223,3679466,3737024,2920991)):
        check_common_prime(*example)
    for p, digit, qv, symbol in ((1093,674,45229411141,17816741080),
                                  (3511,1696,123714986357,46337879278)):
        assert check_wild(p) == (2,digit)
        assert isprime(qv) and (qv-1) % (p*p) == 0 and pow(p,(qv-1)//p,qv) == 1
        assert pow(constants(p,qv)[1], (qv-1)//p,qv) == symbol and symbol not in (0,1)
    check_witness(1093,65581,740,26904,58337)
    check_witness(3511,21067,5,8024,729)
    assert pow(constants(37,1777)[0],48,1777) == 995
    print("Both fixed Kummer characters and local coordinate/true-cofactor samples verified.")

