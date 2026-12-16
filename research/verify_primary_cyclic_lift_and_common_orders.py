"""Check the integral Kummer lift and the finite common-order sieve factors."""

from math import prod

from flint import fmpz
from sympy import isprime, primerange, primitive_root


def evaluate_unit(z, q, powers):
    result = 1
    for a, exponent in powers.items():
        ratio = (1-pow(z,a,q))*pow(1-z,-1,q) % q
        result = result*pow(ratio,exponent,q) % q
    return result


def check_lift(p, t, q):
    nn = p*p
    z2 = pow(int(primitive_root(q)),(q-1)//nn,q)
    z1 = pow(z2,p,q)
    powers = {a: (pow(a,-t,p)*pow(p-1,-1,p)) % p for a in range(1,p)}
    base = evaluate_unit(z1,q,powers)
    values = [evaluate_unit(pow(z2,pow(1+p,i,nn),q),q,powers) for i in range(p)]
    assert prod(values) % q == base
    weights = [(1-p*i) % nn for i in range(p)]
    assert all((weights[(i-1)%p] - (1+p)*weights[i]) % nn == 0 for i in range(p))
    symbols = []
    for k in range(p):
        pi_value = prod(pow(values[(i+k)%p], weights[i], q) for i in range(p)) % q
        symbols.append(pow(pi_value,(q-1)//nn,q))
    assert all(symbols[k] == pow(symbols[0],pow(1+p,k,nn),q) for k in range(p))
    assert pow(symbols[0],p,q) == pow(base,(q-1)//p,q)
    if pow(base,(q-1)//p,q) != 1:
        return None
    assert len(set(symbols)) == 1
    return {pow(z1,j,q):j for j in range(p)}[symbols[0]]


def check_weight_band(bound=60000):
    first = -bound + (1 + bound) % 6
    total = 0
    exceptions = []
    for d in range(first, bound + 1, 6):
        if abs(d) <= 1:
            continue
        total += 1
        power_two = fmpz(2) ** abs(d + 1) - 1
        power_three = fmpz(3) ** abs(d) - 1
        divisor = power_two.gcd(power_three)
        if divisor != 1:
            exceptions.append((d, int(divisor)))
    # ord_683(2)=22 and ord_683(3)=31 give the sole progression.
    assert isprime(683) and 683 % 3 == 2
    assert all((d - 1891) % 2046 == 0 and g == 683 for d, g in exceptions)
    if bound == 60000:
        assert total == 19999 and len(exceptions) == 59
    print(f"Signed weights through {bound}: {total} tested, {len(exceptions)} nonunit gcds, all 683")


def main():
    tests = split = higher = 0
    examples = []
    for p in (5,7,11,13,17,19):
        for q in (q for k in range(1,75) if isprime(q := 6*k*p*p+1)):
            for t in range(2,p-1,2):
                value = check_lift(p,t,q)
                tests += 1
                if value is not None:
                    split += 1
                    if value:
                        higher += 1
                        if p == 7 and len(examples) < 2:
                            examples.append((p,t,q,value))
    print(f"{tests} finite residue tests; {split} first splits; {higher} nonzero second digits")
    print(f"Sample local digits (p,t,q,digit): {examples}")
    factors = [1-(l-1)/l**2 for l in primerange(5,1001)]
    print(f"Density of avoiding all selected common prime divisors through 1000: {prod(factors):.9f}")
    check_weight_band()


if __name__ == "__main__":
    main()
