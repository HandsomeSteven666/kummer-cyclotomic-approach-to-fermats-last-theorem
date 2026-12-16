"""Exact checks for the character-order bounds and the quadratic-norm example."""

from math import gcd, isqrt


def prime(n):
    return n >= 2 and all(n % a for a in range(2, isqrt(n) + 1))


def roots(p, m):
    coefficients = [pow(a, m - 1, p) for a in range(1, p)]
    roots_found = set()
    for y in range(2, p):
        value = 0
        for coefficient in reversed(coefficients):
            value = (value * y + coefficient) % p
        # This is L_m(y)/y. Every y in the loop is invertible.
        if value == 0:
            roots_found.add(y)
    return roots_found


def orbit(y, p):
    return {
        y, pow(y, -1, p), (1-y) % p, pow(1-y, -1, p),
        y * pow(y-1, -1, p) % p, (y-1) * pow(y, -1, p) % p,
    }


def period_sums(p, f, generator):
    totals = [0] * f
    seen = set()
    a = 1
    for exponent in range(p - 1):
        seen.add(a)
        totals[exponent % f] += a
        a = a * generator % p
    assert len(seen) == p - 1 and a == 1
    assert all(s % p == 0 for s in totals)
    return [s // p for s in totals]


def quadratic_lucas_check():
    # gamma = (1 + sqrt(-31))/2 has trace 1, norm 8.
    u = [0, 1]
    v = [2, 1]
    for n in range(2, 31**2 + 1):
        u.append(u[-1] - 8*u[-2])
        v.append(v[-1] - 8*v[-2])
    for j in (1, 2):
        n = 31**j
        assert u[n] % n == 0 and u[n] % (31*n) != 0
        assert gcd(u[n], v[n]) == 1
        assert v[n]**2 + 31*u[n]**2 == 4 * 8**n
    for q, n in [(311, 31), (61, 62)]:
        assert prime(q) and u[n] % q == 0
        assert all(a % q for a in u[1:n])
        symbol = 1 if pow(q, 15, 31) == 1 else -1
        assert (q - symbol) % n == 0
    assert v[31] % 61 == 0

    # Check (4), including the inert/split prime 2 and nontrivial
    # valuations, on two independently chosen pairs of trace and t.
    for trace, t in [(6, 4), (5, 3)]:
        norm = (trace**2 + 31*t*t) // 4
        assert gcd(trace, norm) == 1
        u_prev, u_now = 0, 1
        v_prev, v_now = 2, trace
        for k in range(2, 31**2 + 1):
            u_prev, u_now = u_now, trace*u_now - norm*u_prev
            v_prev, v_now = v_now, trace*v_now - norm*v_prev
            if k in (31, 31**2):
                assert v_now % trace == 0
                for q in range(2, 400):
                    if prime(q) and q % 31 not in (0, 1, 30):
                        assert u_now % q and (v_now // trace) % q


def small_cofactor_check():
    p, bound = 3511, 1000
    allowed = [
        q for q in range(2, bound + 1)
        if prime(q) and q % p not in (0, 1, p-1)
        and pow(q, p-1, p**2) == 1
    ]
    assert allowed == [2]
    integers = [2**j for j in range(bound.bit_length()) if 2**j <= bound]
    triples = [
        (a, b, a+b) for a in integers for b in integers
        if a <= b and gcd(a, b) == 1 and a+b in integers
    ]
    assert triples == [(1, 1, 2)]
    residue = (2 - pow(2, p**4, p**5)) % p**5
    assert residue % p**2 == 0 and residue // p**2 % p == 3409

    # Exact integer inequalities for both cases of the triangle proof at
    # p=7; the bounds increase thereafter, as in the proof.
    assert 4**7 < 7**6 and 2*9**7 < 10**7 and 7**6 > 7*5**6

    # v_2(h_j-h_k)=w. Build sample products with the required valuations,
    # independently of the existence of any integer Fermat point.
    for w in range(1, 9):
        u_j, u_k = 1, 2**w - 1
        for h_j in range(1, 80, 2):
            for h_k in range(1, 80, 2):
                nonzero = h_j*u_j + h_k*u_k
                if nonzero % 2**(w+2) == 2**(w+1):
                    assert (h_j-h_k) % 2**(w+1) == 2**w


if __name__ == "__main__":
    for p, m, expected in [
        (1093, 273, {200, 235, 622, 789, 1092}),
        (1093, 819, {755, 844, 1092}),
        (3511, 1755, {3510}),
    ]:
        assert prime(p) and pow(2, p-1, p*p) == 1
        actual = roots(p, m)
        assert actual == expected
        assert all(not orbit(y, p) <= actual for y in actual)
        print(f"p={p}, m={m}, roots={sorted(actual)}, no complete orbit")
    assert prime(2069)
    assert orbit(2, 2069) == {2, 1035, 2068}
    assert orbit(2, 2069) <= roots(2069, 1551)
    assert period_sums(1093, 4, 5) == [127, 135, 146, 138]
    assert period_sums(3511, 2, 7) == [857, 898]
    assert period_sums(2069, 4, 2) == [260, 252, 257, 265]
    quadratic_lucas_check()
    small_cofactor_check()
    print("Verified the surviving orbit at 2069, three period sums and two Lucas levels.")
    print("Verified the signed cofactor sieve, triangle constants and 2-adic valuations.")
