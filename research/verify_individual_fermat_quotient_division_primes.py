"""Certify the short-divisor sieve without arithmetic in a large Jacobian."""
from math import comb, gcd, prod
from sympy import isprime

from verify_third_obstruction_at_coordinate_primes import forced_primes


def square_test_value(p, m, ell, u):
    difference = (pow(u-1, m, ell) - pow(u, m, ell)) % ell
    return (1 - 8*pow(u, p-m, ell)*difference) % ell


def certificate(p):
    genus = (p-1)//2
    short, nonsquares, undecided = [], [], []
    for m in range(2, p, 2):
        ell = m*p-1
        if not isprime(ell):
            continue
        if 2*m <= 3*genus:
            short.append(ell)
            continue
        for u in range(2, 1000):
            value = square_test_value(p, m, ell, u)
            if pow(value, (ell-1)//2, ell) == ell-1:
                nonsquares.append((ell, u))
                break
        else:
            undecided.append(ell)
    primes = short + [q for q, _ in nonsquares]
    return short, nonsquares, undecided, primes


def square_with_constant_one(poly, ell):
    """Compare with the unique formal square root having constant coefficient 1."""
    degree = (len(poly)-1)//2
    root = [1]
    for i in range(1, degree+1):
        mixed = sum(root[j]*root[i-j] for j in range(1, i))
        root.append((poly[i]-mixed)*pow(2, -1, ell) % ell)
    for i, coefficient in enumerate(poly):
        convolution = sum(root[j]*root[i-j]
                          for j in range(max(0, i-degree), min(i, degree)+1))
        if (convolution-coefficient) % ell:
            return False
    return True


def verify_all_points():
    total = 0
    # For (37,11) the residue degree is six. For (7,97), 97+1 = 2*7**2.
    for p, ell, power in [(7, 41, 1), (11, 109, 1), (13, 103, 1),
                          (37, 11, 3), (7, 97, 1)]:
        cofactor = ell**power+1
        assert cofactor % p == 0
        while cofactor % p == 0:
            cofactor //= p
        assert cofactor < p
        m = cofactor
        for w in range(1, ell):
            wp = pow(w, p, ell)
            y_squared = (1-4*wp) % ell
            if pow(y_squared, (ell-1)//2, ell) not in (0, 1):
                continue
            polynomial = [0]*p
            polynomial[0] = 1
            for i in range(m):
                polynomial[p-m+i] = (4*wp*comb(m, i)*(-1)**(m-i)) % ell
            assert not square_with_constant_one(polynomial, ell)
            total += 1 + (y_squared != 0)
    return total


def lucas_trace(trace, index, modulus):
    """Trace of x**index for x+x**(-1)=trace, by binary doubling."""
    current, following = 2, trace
    for digit in bin(index)[2:]:
        odd = (current*following - trace) % modulus
        if digit == "0":
            current, following = (current*current - 2) % modulus, odd
        else:
            current, following = odd, (following*following - 2) % modulus
    return current


def certified_prime(n, p):
    """For n=m*p**v-1 (even m<p), return an exact primality decision."""
    cofactor = n+1
    while cofactor % p == 0:
        cofactor //= p
    assert n % 2 == 1 and (n+1) % p == 0 and 0 < cofactor < p
    if not isprime(n):
        # isprime uses a compositeness witness in this size range for a negative
        # answer. Independently verify compositeness by a factor or strong witness.
        odd, shifts = n-1, 0
        while odd % 2 == 0:
            odd //= 2
            shifts += 1
        for base in range(2, n):
            if gcd(base, n) > 1:
                return False
            power = pow(base, odd, n)
            if power == 1:
                continue
            for _ in range(shifts):
                if power == n-1:
                    break
                power = power*power % n
            else:
                return False
        raise AssertionError(("no compositeness witness", n))
    for trace in range(3, n):
        if gcd(trace*trace-4, n) != 1:
            continue
        if lucas_trace(trace, n+1, n) != 2:
            continue
        if gcd(lucas_trace(trace, (n+1)//p, n)-2, n) == 1:
            return True
    raise AssertionError(("no primality certificate", n))


def decimal_order(number):
    digits = number.bit_length()*30103//100000
    while number < 10**digits:
        digits -= 1
    while number >= 10**(digits+1):
        digits += 1
    return digits


def verify_deep_layers(p, first_layer):
    accumulated = 1
    all_primes = set()
    counts = (893, 617, 156, 119, 106)
    orders = (7136, 14674, 17168, 19578, 22176)
    for v, (count, order) in enumerate(zip(counts, orders), start=1):
        bound = p-1 if v <= 2 else (3*p-5)//8
        primes = []
        for m in range(2, bound+1, 2):
            n = m*p**v - 1
            if certified_prime(n, p):
                primes.append(n)
        if v == 1:
            assert set(primes) == set(first_layer)
        assert not all_primes.intersection(primes)
        all_primes.update(primes)
        accumulated *= prod(primes)
        assert (len(primes), decimal_order(accumulated)) == (count, order)
        print(f"v={v}, primes={count}, endpoints={primes[0]},{primes[-1]}, "
              f"cumulative decimal order={order}")
    assert len(all_primes) == 1891
    positive = forced_primes(p, 1000)
    assert len(positive) == 32 and not all_primes.intersection(positive)
    assert decimal_order(accumulated*prod(positive)) == 22392
    print("Both residue classes: 1923 distinct primes, cumulative decimal order=22392")


if __name__ == "__main__":
    p = 16843
    short, extra, unresolved, primes = certificate(p)
    for q, u in extra:
        m = (q+1)//p
        # Independently clear the denominator in R(u) before applying Euler's criterion.
        value = pow(u, p, q)*(1-pow((u-1)*pow(u, -1, q), m, q))
        assert pow((1+8*value) % q, (q-1)//2, q) == q-1
    assert len(set(primes)) == len(primes)
    assert all((q+1) % p == 0 and (q+1) % (p*p) for q in primes)
    print(f"p={p}, short={len(short)}, nonsquare={len(extra)}, "
          f"undecided={len(unresolved)}, total={len(primes)}")
    print(f"min={min(primes)}, max={max(primes)}, largest witness u={max(u for _,u in extra)}")
    product = prod(primes)
    # Exact base-ten threshold, no conversion of the large integer to a decimal string.
    digits = decimal_order(product)
    print(f"floor(log10(product))={digits}, sample={extra[:3]}")
    assert 909521 in short
    assert (len(short), len(extra), len(unresolved), digits) == (670, 223, 0, 7136)
    print(f"Checked the square obstruction for {verify_all_points()} finite noncuspidal points.")
    verify_deep_layers(p, primes)
