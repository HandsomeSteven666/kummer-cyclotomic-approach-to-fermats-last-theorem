"""Screen joint coordinate-ratio orders by exact norms of cyclotomic trinomials."""

from argparse import ArgumentParser
from math import gcd, prod

from flint import fmpz, fmpz_poly
from sympy import primerange


def possible_primes(norm, order, trial_primes):
    # Once every untested prime is above the fifth root, the remaining
    # integer cannot have any fifth-power prime divisor.
    remaining = norm
    for prime in trial_primes:
        if prime**5 > remaining:
            return
        if remaining % prime:
            continue
        exponent = 0
        while remaining % prime == 0:
            remaining //= prime
            exponent += 1
        if exponent >= 5 and (prime-1) % order == 0 and prime >= 5:
            yield prime
    if remaining < (trial_primes[-1]+1)**5 or fmpz(remaining).is_prime():
        return
    factors = fmpz(remaining).factor()
    assert prod(int(prime)**exponent for prime, exponent in factors) == remaining
    for prime, exponent in factors:
        prime = int(prime)
        assert fmpz(prime).is_prime()
        if exponent >= 5 and (prime-1) % order == 0 and prime >= 5:
            yield prime


def lifted_zeros(p, n, r, s):
    modulus = p**5
    for element in range(2, p):
        root = pow(element, (p-1)//n, p)
        if all(pow(root, n//int(q), p) != 1 for q, _ in fmpz(n).factor()):
            break
    else:
        raise ValueError("primitive root not found")
    root = pow(root, p**4, modulus)
    return [i for i in range(1,n+1) if gcd(i,n) == 1
            and (1+pow(root,i*r,modulus)+pow(root,i*s,modulus)) % modulus == 0]


def check(limit):
    shapes = exact = prime_tests = 0
    survivors = []
    trial_primes = list(primerange(2,2000))
    for n in range(1,limit+1):
        previous_shapes = shapes
        cyclotomic = fmpz_poly.cyclotomic(n)
        units = [i for i in range(1,n+1) if gcd(n,i) == 1]
        seen = set()
        covered = 0
        for r in range(n):
            for s in range(r,n):
                if gcd(n,gcd(r,s)) > 1:
                    continue
                covered += 1
                if (r,s) in seen:
                    continue
                shapes += 1
                for a,b in ((r,s),(-r,s-r),(-s,r-s)):
                    for i in units:
                        seen.add(tuple(sorted((a*i % n, b*i % n))))
                coefficients = [0]*(s+1)
                for exponent in (0,r,s):
                    coefficients[exponent] += 1
                norm = abs(int(cyclotomic.resultant(fmpz_poly(coefficients))))
                if not norm:
                    assert (n,r,s) == (3,1,2)
                    exact += 1
                    continue
                for p in possible_primes(norm,n,trial_primes):
                    prime_tests += 1
                    positions = lifted_zeros(p,n,r,s)
                    if positions:
                        survivors.append((n,r,s,p,positions))
        assert covered == len(seen)
        # Burnside, independently of the enumeration. The three fixed-vector
        # counts correspond to identity, transposition, and a three-cycle.
        divisors = {n: 1}
        for prime, _ in fmpz(n).factor():
            divisors.update({d//int(prime): -sign for d,sign in divisors.items()})
        fixed = sum(sign*(gcd(i-1,d)**2+3*gcd(i*i-1,d)+2*gcd(i*i+i+1,d))
                    for d,sign in divisors.items() for i in units)
        assert fixed == 6*len(units)*(shapes-previous_shapes)
    return shapes, exact, prime_tests, survivors


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--limit",type=int,default=320)
    limit = parser.parse_args().limit
    print("order limit, shapes, exact triangles, prime tests, survivors:")
    print(limit, *check(limit))
