"""Check the two scalar Newton conditions against the actual six-ratio invariants."""

from math import comb, isqrt


def trace_power(n, j, reciprocal, modulus=None):
    """Fast power in the monogenic cubic, then take the Newton trace."""
    if reciprocal:
        # r_i*r_k satisfy Z^3 = j^2 - j Z^2.
        cubic = [j*j, 0, -j]
        initial = [3, -j, j*j]
    else:
        cubic = [-j, j, 0]
        initial = [3, 0, 2*j]

    def multiply(x, y):
        values = [0]*5
        for a in range(3):
            for b in range(3):
                values[a+b] += x[a]*y[b]
        for k in (4, 3):
            for i, c in enumerate(cubic):
                values[k-3+i] += c*values[k]
        return [z % modulus for z in values[:3]] if modulus else values[:3]

    power, base = [1, 0, 0], [0, 1, 0]
    while n:
        if n % 2:
            power = multiply(power, base)
        n //= 2
        if n:
            base = multiply(base, base)
    value = sum(a*b for a, b in zip(power, initial))
    return value % modulus if modulus else value


def explicit_newton(n, j):
    if n == 1:
        return 0
    a0 = 2*n % 3
    B = (n-2*a0)//3
    assert B >= 1 and B % 2 == 1
    total = 0
    seen = set()
    for k in range((B-1)//2 + 1):
        a, b = a0+3*k, B-2*k
        assert a >= 0 and b >= 1 and 2*a+3*b == n
        seen.add((a, b))
        coefficient, rem = divmod(n*comb(a+b, a), a+b)
        assert not rem
        assert coefficient == 2*comb(a+b-1, b) + 3*comb(a+b-1, a)
        total += coefficient*j**k
    assert seen == {(a, (n-2*a)//3) for a in range(n//2 + 1) if (n-2*a) % 3 == 0}
    return -j**(a0+B) * total


def check_local():
    cases = 0
    mixed_count = 0
    accepted = [0, 0, 0, 0]
    for p in range(5, 114):
        if any(p % r == 0 for r in range(2, isqrt(p)+1)):
            continue
        for t in range(2, p):
            v = t*(1-t) % p
            j0 = (1-v)**3 * pow(v, -2, p) % p
            history = []
            for depth in (1, 2, 3, 4):
                N, modulus = p**(depth-1), p**depth
                a, b = pow(t, N, modulus), pow(1-t, N, modulus)
                linear = (a+b-1) % modulus == 0
                quadratic = (1-a+a*a-pow(1-v, N, modulus)) % modulus == 0
                check_values = []
                for j in (j0, j0-p*(t+1)):
                    s = trace_power(N, j, False, modulus)
                    m = (trace_power(N, j, True, modulus) + pow(j, N, modulus)) % modulus
                    check_values.append((s, m))
                    assert linear == (s == 0)
                    assert (linear and quadratic) == (s == 0 and m == 0)
                    cases += 1
                assert check_values[0] == check_values[1]
                s, m = check_values[0]
                history.append((quadratic, m))
                for lower_quadratic, lower_m in history:
                    assert (linear and lower_quadratic) == (s == 0 and lower_m == 0)
                    mixed_count += 1
                if linear:
                    accepted[depth-1] += 1
    return cases, mixed_count, accepted


if __name__ == "__main__":
    explicit_count = 0
    for n in range(1, 100, 2):
        for j in range(-4, 7):
            assert trace_power(n, j, False) == explicit_newton(n, j)
            explicit_count += 1
    cases, mixed, passed = check_local()
    print(f"{explicit_count} exact Newton expansions, including n=1 and a=0 endpoints.")
    print(f"{cases} modular pairs at two integer lifts; {mixed} mixed-precision tests.")
    print(f"Linear passes at precisions 1 through 4, including equiharmonic residues: {passed}.")
