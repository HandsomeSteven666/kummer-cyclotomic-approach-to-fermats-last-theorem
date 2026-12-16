"""Small exact oracle and word-size certificates for p=2147483693. Never runs that full sieve."""

from math import comb, gcd, isqrt, prod


TARGET = 2147483693
MODULUS = 2305843145578905601
ROOT = 13
MIXED_MODULUS = 2310346651874623489


def trial_prime(n):
    return n >= 2 and all(n % x for x in range(2, isqrt(n) + 1))


def lucas(n, g, factors):
    assert prod(p**v for p, v in factors.items()) == n-1
    assert pow(g, n-1, n) == 1
    assert all(gcd(pow(g, (n-1)//p, n)-1, n) == 1 for p in factors)


def integer_certificates():
    p = TARGET
    q = (p-1)//4
    n = q-1
    q_factors = {2: 1, 3: 1, 7: 1, 23: 1, 555767: 1}
    aux_factors = {2: 30, 3: 1, 5: 2, 17: 1, 1684301: 1}
    mixed_factors = {2: 24, 3: 4, 7: 1, 19: 1, 23: 1, 555767: 1}
    assert all(trial_prime(f) for f in set(q_factors) | set(aux_factors) | set(mixed_factors))
    lucas(q, 3, q_factors)
    lucas(p, 2, {2: 2, q: 1})
    lucas(MODULUS, ROOT, aux_factors)
    lucas(MIXED_MODULUS, 11, mixed_factors)
    assert n == 966 * 555767 == (1 << 29) + 10
    assert 2*n-1 - (1 << 30) == 19
    assert min(MODULUS, MIXED_MODULUS) > 2*p*q
    assert (MIXED_MODULUS-1) % n == (MIXED_MODULUS-1) % (1 << 21) == 0
    assert pow(ROOT, (MODULUS-1)//(1 << 30), MODULUS) == 464042932646993044
    assert pow(2, q*q, p) == 2074740843
    assert pow(2, q, p) == 72742850
    assert pow(11, (MIXED_MODULUS-1)//n, MIXED_MODULUS) == 585425802015378372
    assert pow(2, p-1, p*p) == 1 + 850305479*p
    assert n*(p-1)//2 == 576460774852002012
    divisors = [3, 13, 5, 3, 29, 1409, 3, 5, 31, 3, 7, 19, 3, 107, 13, 3]
    assert all(((1 << 31)+offset) % d == 0 for offset, d in zip(range(13,45,2), divisors))


def ntt(values, inverse=False):
    n = len(values)
    assert n & (n-1) == 0 and (MODULUS-1) % n == 0
    data = [x % MODULUS for x in values]
    rev = 0
    for i in range(1, n):
        mask = n >> 1
        while rev & mask:
            rev ^= mask
            mask >>= 1
        rev ^= mask
        if i < rev:
            data[i], data[rev] = data[rev], data[i]
    length = 2
    while length <= n:
        step = pow(ROOT, (MODULUS-1)//length, MODULUS)
        if inverse:
            step = pow(step, -1, MODULUS)
        half = length//2
        for start in range(0, n, length):
            weight = 1
            for i in range(start, start+half):
                x, y = data[i], weight*data[i+half] % MODULUS
                data[i], data[i+half] = (x+y) % MODULUS, (x-y) % MODULUS
                weight = weight*step % MODULUS
        length *= 2
    if inverse:
        scale = pow(n, -1, MODULUS)
        data = [x*scale % MODULUS for x in data]
    return data


def short_cyclic_product(a, b):
    n = len(a)
    padded = 1 << n.bit_length()
    spectrum = [u*v % MODULUS for u, v in zip(
        ntt(a+[0]*(padded-n)), ntt(b+[0]*(padded-n)))]
    linear = ntt(spectrum, inverse=True)
    for degree in range(padded, 2*n-1):
        tail = sum(a[i]*b[degree-i] for i in range(degree-n+1, n))
        linear[degree-padded] = (linear[degree-padded]-tail) % MODULUS
        linear.append(tail % MODULUS)
    cyclic = [(linear[i]+(linear[i+n] if i+n < len(linear) else 0)) % MODULUS
              for i in range(n)]
    centered = [x if x <= MODULUS//2 else x-MODULUS for x in cyclic]
    assert centered == [sum(a[i]*b[(k-i) % n] for i in range(n)) for k in range(n)]
    return centered


def bernoulli_oracle(p):
    values = [1]
    for m in range(1, p-2):
        total = sum(comb(m+1, k)*values[k] for k in range(m))
        values.append(-total*pow(m+1, -1, p) % p)
    return values


def small_screen(p, rader_root):
    q = (p-1)//4
    n = q-1
    assert trial_prime(q) and pow(2, (p-1)//2, p) != 1 and pow(2, 4, p) != 1
    rader_powers = [pow(rader_root, t, q) for t in range(n)]
    assert len(set(rader_powers)) == n
    omega, theta = pow(2, 16, p), pow(2, q*q, p)
    kernel = [pow(omega, exponent, p) for exponent in rader_powers]
    kernel = [v-p if v>p//2 else v for v in kernel]
    rows = []
    for v in (0, 1):
        signs = [2*(pow(2, 4*u+q*v, p) % 2)-1 for u in range(q)]
        a = [signs[rader_powers[-t % n]] for t in range(n)]
        convoluted = short_cyclic_product(a, kernel)
        row = [0]*q
        row[0] = sum(signs) % p
        for t, ell in enumerate(rader_powers):
            row[ell] = (signs[0]+convoluted[t]) % p
        rows.append(row)
    result = {}
    scaled = {}
    fermat_quotient = (pow(2, p-1, p*p)-1)//p
    for ell in range(q):
        for t in (1, 3):
            k = (4*ell+q*t) % (p-1) + 1
            value = (rows[0][ell]+pow(theta,t,p)*rows[1][ell]) % p
            if k == p-1:
                assert value == fermat_quotient
                continue
            scaled[k-1] = value
            result[k] = value*k*pow(pow(2,k,p)-1,-1,p) % p
    oracle = bernoulli_oracle(p)
    assert set(result) == set(range(2,p-1,2))
    assert all(value == oracle[k] for k, value in result.items())
    for y in range(1, min(10, p)):
        coefficient = sum(value*pow(y, -j, p) for j, value in scaled.items())
        expected = (p-1)//2 * (2*(y % 2)-1) - fermat_quotient*y
        assert (coefficient-expected) % p == 0
    return sorted(k for k, value in result.items() if value == 0)


if __name__ == "__main__":
    integer_certificates()
    print("Target parameters, prime factors, primitive roots, and lift bounds verified.")
    for p, root in ((53,2),(149,2),(173,3),(269,2),(389,5)):
        print(p, small_screen(p, root))
