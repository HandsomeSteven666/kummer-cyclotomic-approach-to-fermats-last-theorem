"""Local compatibility and fixed-place reciprocity at p=13.

Coordinates are (a,b,c), with c the coordinate divisible by p. The
linear forms tested are a+c, b+c, p*(a+b). The two fixed integers a,c
admit local choices of b, possibly different in each completion. These
checks impose neither the three weight-one equations nor a global
integer value of b satisfying the Fermat equation.
"""

from math import gcd, isqrt


P = 13
A = 1_888_345_330
C = -1_888_345_329
DATA = (
    # prime, argument of G, normalized (c/a,b/a), common residue,
    # (rational, weighted) for a-zeta*c and b-zeta*c respectively.
    (8191, 2, 42, 7359, 2, (6, 2), (6, 5)),
    (2731, -2, 372, 278, 2603, (2, 0), (2, 5)),
)


def prime(n):
    return n > 1 and all(n % k for k in range(2, isqrt(n)+1))


def check_seven_character_example():
    p = 607
    assert prime(p)
    q = 2**p - 1
    lucas = 4
    for _ in range(p-2):
        lucas = (lucas*lucas-2) % q
    assert lucas == 0 and q > 9*p**18 and q > 16*p**20
    # Scan all irregular indices, including those above 592.
    inverse = [0] + [pow(i, -1, p) for i in range(1, p)]
    bernoulli = [1]
    for n in range(1, p-2):
        coefficient = 1
        total = 0
        for j, value in enumerate(bernoulli):
            total += coefficient*value
            coefficient = coefficient*(n+1-j)*inverse[j+1] % p
        bernoulli.append(-total*inverse[n+1] % p)
    assert [j for j in range(2, p-1, 2) if bernoulli[j] == 0] == [592]
    aux = 20639
    e = 34
    assert prime(aux) and aux == e*p+1 < p*p-p
    w = pow(2, e//2, aux)
    assert w == 7238 and pow(2, e, aux) == 6862
    sine = product = 1
    correction = 0
    for j in range(1, (p+1)//2):
        k = j**(p-1-592)
        sine = sine*pow(pow(w, j, aux)-pow(w, -j, aux), k, aux) % aux
        product = product*pow(pow(2, e*j, aux)-1, k, aux) % aux
        correction += j*k
    assert sine == product*pow(2, -(e//2)*correction, aux) % aux == 20355
    assert pow(sine, e, aux) == 9716
    print("p=607: B_592 vanishes modulo 607; Lucas-Lehmer and both point-count bounds verified.")
    print("p=607: unique irregular index 592; LLV gives Q=20355, Q^34=9716 modulo 20639.")


def fixed_pair(q, argument, a, c):
    roots = [v for v in range(2, q) if pow(v, P, q) == 1]
    assert len(roots) == P-1
    plain = weighted = 0
    for zeta in roots:
        assert (a-zeta*c) % q
        read = pow(a-zeta*c, (q-1)//P, q)
        residue_log = next(j for j in range(P) if pow(zeta, j, q) == read)
        zeros = [j for j in range(1, P) if (1-argument*pow(zeta, j, q)) % q == 0]
        assert len(zeros) == 1
        plain += residue_log
        weighted += zeros[0]*residue_log
    return plain % P, weighted % P


def count_with_weight_one(q, z):
    """Count unit triples in the projective chart a=1, before and after each test."""
    roots = [pow(z, j, q) for j in range(P)]
    e = (q-1)//P
    logs = {r: i for i, r in enumerate(roots)}
    symbol = [None] + [logs[pow(v, e, q)] for v in range(1, q)]
    fibers = {}
    for b in range(1, q):
        fibers.setdefault(pow(b, P, q), []).append(b)

    def kappa(v):
        result = -e
        for j in range(1, P):
            result -= 2*pow(j, -1, P)*symbol[(v-roots[j]) % q]
        return result % P

    counts = [0, 0, 0]
    for c in range(1, q):
        for b in fibers.get((-1-pow(c, P, q)) % q, ()):
            counts[0] += 1
            if not symbol[(1+c) % q] == symbol[(b+c) % q] == symbol[P*(1+b) % q]:
                continue
            counts[1] += 1
            t, w, u = -pow(c, -1, q) % q, -b*pow(c, -1, q) % q, -pow(b, -1, q) % q
            if (kappa(t), kappa(w), kappa(u)) == (-e % P, -e % P, 0):
                counts[2] += 1
    return counts


def main():
    assert A+C == 1 and gcd(A, C) == 1 and A % (P*P) == 1 and C % (P*P) == 0
    assert A % 2 == 0 and C % 3 == 0
    rows = []
    for q, argument, x, y, common, first, second in DATA:
        assert prime(q) and (1-argument**P)//(1-argument) == q
        exponent = (q-1)//P
        assert x % q and y % q and (1+pow(x, P, q)+pow(y, P, q)) % q == 0
        assert [pow(u, exponent, q) for u in (1+x, x+y, P*(1+y))] == [common]*3
        multiplier = A % q
        b = y*multiplier % q
        assert multiplier == pow(1+x, -1, q) and C % q == multiplier*x % q
        assert (A**P+b**P+C**P) % q == 0 and (P*b**(P-1)) % q
        linear = [(A+C) % q, (b+C) % q, (P*(A+b)) % q]
        assert all(pow(u, exponent, q) == 1 for u in linear)
        assert fixed_pair(q, argument, 1, x) == fixed_pair(q, argument, A, C) == first
        assert fixed_pair(q, argument, y, x) == fixed_pair(q, argument, b, C) == second
        print(q, "scaled (a,b,c) =", (A % q, b, C % q),
              "linear =", linear, "fixed pairs =", first, second)
        rows.append(first)
    (b, d), (h, dm) = rows
    determinant = (b*dm-h*d) % P
    assert (b, h, d, dm) == (6, 2, 2, 0) and determinant == 9
    print("fixed total =", (b, h, d, dm), "det =", determinant,
          "two B-readings =", (DATA[0][5][0], DATA[0][6][0]))


if __name__ == "__main__":
    main()
    assert count_with_weight_one(8191, 2) == [9464, 60, 0]
    assert count_with_weight_one(2731, -2) == [1352, 8, 0]
    check_seven_character_example()
