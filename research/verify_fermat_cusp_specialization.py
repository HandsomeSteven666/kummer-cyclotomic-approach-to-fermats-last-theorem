"""Finite linear algebra and polynomial identities for the specialization note."""

from itertools import permutations
from math import lcm

from sympy import expand, n_order, primerange, primitive_root, symbols


def rank(rows, p):
    basis = {}
    for row in rows:
        entries = [x % p for x in row]
        for col in sorted(basis):
            a = entries[col]
            if a:
                entries = [(x-a*y) % p for x, y in zip(entries, basis[col])]
        col = next((k for k, x in enumerate(entries) if x), None)
        if col is not None:
            inverse = pow(entries[col], -1, p)
            basis[col] = [x*inverse % p for x in entries]
    return len(basis)


def check_lines(p):
    lines = [(1, -1, 0), (0, 1, -1), (1, 1, -2)]
    order = lcm(2, int(n_order(2, p)))
    g = int(primitive_root(p))
    if order < p-1:
        prefix = 1
        for bit in bin(g)[3:]:
            prefix *= 2
            if bit == "1":
                lines.append((prefix, 1, -prefix-1))
                prefix += 1
        assert prefix == g
    assert len(lines) <= 2+g.bit_count()
    for k in range(p-1):
        rows = [[pow(s, k, p) if s % p else 0 for s in line] for line in lines]
        assert rank(rows[:3], p) == (2 if (k-1) % order == 0 else 3)
        assert rank(rows, p) == (2 if k == 1 else 3)
    return len(lines)


def check_orbits():
    for p in (5, 7, 11):
        for vector in ([(0, 0)]*3, [(1, 0)]*3, [(1, 0), (-1, 0), (0, 0)],
                       [(1, 0), (0, 1), (-1, -1)], [(1, 1), (2, 1), (0, 2)],
                       [(0, 1), (1, 1), (2, 1)]):
            diff = [[x-y for x, y in zip(vector[i], vector[i+1])] for i in range(2)]
            r = rank(diff, p)
            epsilon = int(any(sum(values) % p for values in zip(*vector)))
            for parity in (0, 1):
                orbit, invariant = [], []
                for perm in permutations(range(3)):
                    inv = sum(a > b for i, a in enumerate(perm) for b in perm[i+1:])
                    row = [(-1)**(parity*inv)*x for j in perm for x in vector[j]]
                    orbit.append(row)
                    switched = row[2:4]+row[0:2]+row[4:]
                    invariant.append([x+(-1)**parity*y for x, y in zip(row, switched)])
                assert rank(orbit, p) == 2*r+epsilon
                assert rank(invariant, p) == r+(1-parity)*epsilon


def check_quotient_functions():
    a, b, c, z = symbols("a b c z")
    e1, e2, e3 = a+b+c, a*b+b*c+c*a, a*b*c
    delta = (a-b)*(b-c)*(c-a)
    forward = (a+z*b)*(b+z*c)*(c+z*a)
    reverse = (b+z*a)*(c+z*b)*(a+z*c)
    symmetric = e1*e2 + (2*(z+1/z)-5)*e3
    assert expand(forward+reverse-z*(1+z)*symmetric) == 0
    assert expand(forward-reverse-z*(z-1)*delta) == 0
    assert expand((a+z*c)*(b+z*c)-(a*b+z*c*(a+b)+z*z*c*c)) == 0
    assert expand((a+z*b)*(b+z*a)-z*((a+b)**2+(z+1/z-2)*a*b)) == 0


if __name__ == "__main__":
    check_quotient_functions()
    check_orbits()
    primes = list(primerange(5, 1010))
    lengths = [check_lines(p) for p in primes]
    print(f"{len(primes)} primes through {primes[-1]}, {sum(p-1 for p in primes)} weights")
    print(f"Three fixed lines suffice at {lengths.count(3)} primes; "
          f"maximum number tested using the binary rule: {max(lengths)}")
