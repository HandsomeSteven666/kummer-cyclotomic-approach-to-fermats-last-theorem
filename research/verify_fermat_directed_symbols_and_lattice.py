"""Check directed Jacobi kernels, exact integer lattices and local gcd digits."""

from itertools import combinations
from math import gcd, isqrt, prod

import numpy as np
from flint import fmpz, fmpz_mat, nmod_mat
from sympy import integer_nthroot, isprime, primitive_root


def primes_and_digits(limit):
    data = []
    for q in range(101, 2_000_000, 50):
        if q % 125 == 1 or not isprime(q):
            continue
        eta = pow(int(primitive_root(q)), (q - 1) // 25, q)
        zeta = pow(eta, 5, q)
        if any(pow(1 - pow(zeta, i, q), (q - 1) // 5, q) != 1 for i in range(1, 5)):
            continue
        assert pow(5,(q-1)//5,q) == 1
        data.append((q, eta, zeta, ((q - 1) // 25) % 5))
        if len(data) == limit:
            return data
    raise ValueError("not enough primes")


def jacobi(q, zeta):
    """Count the five Jacobi coefficients by modular powering over the whole residue field."""
    x = np.arange(q, dtype=np.int64)
    power = (q - 1) // 5
    values = np.ones(q, dtype=np.int64)
    while power:
        if power & 1:
            values = values * x % q
        x = x * x % q
        power //= 2
    table = np.zeros(q, dtype=np.int8)
    for i in range(5):
        table[pow(zeta, i, q)] = i
    chi = table[values][2:]
    return np.bincount((-chi - chi[::-1]) % 5, minlength=5).tolist()


def directed_table(data):
    coefficients = [jacobi(q, zeta) for q, _, zeta, _ in data]
    teich = [pow(i, 5, 25) for i in range(1, 5)]
    eigenvalue = sum((2 * i // 5) * pow(s, -3, 25) for i, s in enumerate(teich, 1))
    exponents = [pow(4 * eigenvalue * s**3, -1, 25) for s in teich]
    matrix = []
    for index, (ell, eta, zeta, _) in enumerate(data):
        logs = {pow(eta, i, ell): i for i in range(25)}
        row = []
        for source, vector in enumerate(coefficients):
            if source == index:
                row.append(None)
                continue
            z = 1
            for s, exponent in zip(teich, exponents):
                j = sum(c * pow(zeta, s * h, ell) for h, c in enumerate(vector))
                z = z * pow(j, exponent, ell) % ell
            row.append(logs[pow(z, (ell - 1) // 25, ell)])
        matrix.append(row)
    return matrix


def example(data, matrix):
    """Match three pairs, retaining the same positive multiplicities towards both targets."""
    candidates = []
    for i, j in combinations(range(len(data)), 2):
        exponent = -data[i][3] * pow(data[j][3], -1, 5) % 5
        observed = {r for r, row in enumerate(matrix) if r not in (i, j)
                    and (row[i] + exponent * row[j]) % 5 == 0 and row[j] % 5}
        candidates.append(((i, j), observed))
    neighbours = [set() for _ in candidates]
    for b, (right, r_good) in enumerate(candidates):
        for a, (left, l_good) in enumerate(candidates[:b]):
            if not (set(right) <= l_good and set(left) <= r_good):
                continue
            if not any(matrix[r][left[0]] % 5 for r in right):
                continue
            if not any(matrix[r][right[0]] % 5 for r in left):
                continue
            neighbours[a].add(b)
            neighbours[b].add(a)
            common = sorted(neighbours[a] & neighbours[b])
            if common:
                return [candidates[v][0] for v in (common[0], a, b)]
    return []


def bezout(a, b):
    u, v, next_u, next_v = 1, 0, 0, 1
    while b:
        q, r = divmod(a, b)
        a, b, u, next_u, v, next_v = b, r, next_u, u - q * next_u, next_v, v - q * next_v
    return a, u, v


def shortest(normal):
    n, m, k = normal
    g, u, v = bezout(n, m)
    assert gcd(g, k) == 1
    b, c = (m // g, -n // g, 0), (-u * k, -v * k, g)
    def dot(x, y):
        return sum(i * j for i, j in zip(x, y))
    while True:
        if dot(c, c) < dot(b, b):
            b, c = c, b
        size, mixed = dot(b, b), dot(b, c)
        if 2 * abs(mixed) <= size:
            assert dot(b, normal) == 0
            return b
        q = (2 * mixed + size) // (2 * size)
        c = tuple(a - q * h for a, h in zip(c, b))


def cofactors(a, b, c, p, modulus):
    def quotient(x, y):
        return sum(pow(x, p-1-i, modulus) * pow(-y, i, modulus) for i in range(p)) % modulus
    return [quotient(b, c), quotient(c, a), quotient(a, b)]


def check_gcd_digits():
    count = 0
    for p in (5, 7, 11, 13, 19, 37):
        for ell in (2, 3, 5, 7, 11):
            if ell == p:
                continue
            for e in (1, 2, 3, 4):
                modulus = ell**(p*e+4)
                # The principal units form an ell-group; the exponential inverse only needs its order.
                root_exponent = pow(p, -1, modulus // ell)
                for unit in (1, ell+1):
                    a = ell**e
                    b = unit
                    c = -b * pow(1 + pow(a * pow(b,-1,modulus), p, modulus),
                                 root_exponent, modulus) % modulus
                    assert (pow(a,p,modulus)+pow(b,p,modulus)+pow(c,p,modulus)) % modulus == 0
                    aa, ab, ac = cofactors(a,b,c,p,modulus)
                    common = gcd(modulus, gcd(aa + ab, aa + ac))
                    r, m = 0, p+1
                    while m % ell == 0:
                        r, m = r+1, m//ell
                    expected = min(e,r) + int(ell == 2 and r == e)
                    assert common == ell**expected
                    assert ((ab+ac)*a + (ac+aa)*b + (aa+ab)*c) % modulus == 0
                    count += 1
    return count


def check_lattice():
    cases = 0
    for step in range(21, 121):
        z = 19 + 2 * step**2
        a, b, c = 5*z-4, z+2, z
        if gcd(a,b) != 1:
            continue
        normal = ((b+c)//2, (c+a)//2, (a+b)//2)
        assert shortest(normal) in ((3,4,-5),(-3,-4,5))
        cases += 1
    return cases


def check_image():
    cases = 0
    for p in (5, 7, 11, 13, 19, 37):
        for ell in (3,5,7,11,13,17,19,23,29,31,37,41):
            if p == ell or (ell-1) % p == 0:
                continue
            root = lambda x: pow(x % ell, pow(p,-1,ell-1), ell)
            points = [(x, root(-1-pow(x,p,ell)), 1) for x in range(ell)] + [(1,ell-1,0)]
            for x, y, z in points:
                values = cofactors(x,y,z,p,ell)
                assert any(values)
                assert ((values[1]+values[2])*x + (values[0]+values[2])*y +
                        (values[0]+values[1])*z) % ell == 0
                if 0 in (x,y,z):
                    i = (x,y,z).index(0)
                    unit = values[(i+1)%3]
                    assert (unit*p-values[i]) % ell == 0 and values[(i+2)%3] == unit
                elif (p-1) % (ell-1) == 0:
                    assert values == [1,1,1]
                elif (p+1) % (ell-1) == 0:
                    a,b,c = values
                    assert (a*b+b*c+c*a) % ell == 0 and pow(a*b*c,(ell-1)//2,ell) == 1
                cases += 1
    return cases


def check_quintic_image_equation():
    ell, degree = 10007, 20
    inv = pow(5, -1, ell-1)
    points = []
    for x in range(1, 350):
        y = pow((-1-x**5) % ell, inv, ell)
        a, b, c = cofactors(x, y, 1, 5, ell)
        if c:
            points.append((a*pow(c,-1,ell) % ell, b*pow(c,-1,ell) % ell))
    def evaluation(d):
        monomials = [(i,j) for i in range(d+1) for j in range(d-i+1)]
        return nmod_mat([[pow(a,i,ell)*pow(b,j,ell) % ell for i,j in monomials]
                         for a,b in points], ell)
    assert evaluation(degree-1).rank() == 210
    kernel, dimension = evaluation(degree).nullspace()
    assert dimension == 1
    boundary = [1]
    for _ in range(5):
        boundary = [sum(boundary[j-k] for k in range(5) if 0 <= j-k < len(boundary))
                    for j in range(len(boundary)+4)]
    scale = int(kernel[0,0])
    assert scale and all(int(kernel[j,0]) == scale*b % ell for j,b in enumerate(boundary))
    return len(points)


def bounded_ratio(residue, modulus, bound):
    assert modulus > 2*bound**2
    rem, r, previous, current = modulus, residue, 0, 1
    while r:
        if r <= bound and abs(current) <= bound and gcd(r,current) == 1:
            return (r,current) if current > 0 else (-r,-current)
        q, t = divmod(rem, r)
        rem, r, previous, current = r, t, current, previous-q*current
    return None


def check_marked_ratios():
    checks = recovered = 0
    for ell in (101, 151, 251, 401, 601):
        for e in (1, 2, 3):
            modulus = ell**(5*e)
            g = pow(int(primitive_root(ell)), (ell-1)//5, ell)
            for j in range(1,5):
                xi = pow(g,j,ell)
                # The derivative is a unit modulo all powers of this prime.
                while (pow(xi,5,modulus)-1) % modulus:
                    xi = (xi-(pow(xi,5,modulus)-1)*pow(5*xi**4,-1,modulus)) % modulus
                a, b, c = ell**e, -xi, 1
                aa, ab, ac = cofactors(a,b,c,5,modulus)
                t = ab*pow(ac,-1,modulus) % modulus
                phi = sum(ab**k * ac**(4-k) for k in range(5))
                assert aa == 0 and gcd(phi,modulus) == ell**e
                assert (t*(1+a) - xi+a) % modulus == 0
                bound = isqrt((modulus-1)//2)
                ratio = bounded_ratio((-xi) % modulus, modulus, bound)
                if ratio is not None:
                    u,v = ratio
                    assert max(abs(u),v) <= bound and gcd(u,v) == 1 and (u+xi*v) % modulus == 0
                    recovered += 1
                checks += 1
    # Compare the reconstruction to exhaustive search for all residues of small moduli.
    for modulus in (101,125,221):
        bound = isqrt((modulus-1)//2)
        values = {u*pow(v,-1,modulus) % modulus: (u,v) for v in range(1,bound+1)
                  if gcd(v,modulus) == 1 for u in range(-bound,bound+1) if u and gcd(u,v) == 1}
        for r in range(1,modulus):
            assert bounded_ratio(r,modulus,bound) == values.get(r)
    assert recovered
    return checks, recovered


def check_irregular_support(p, max_exponent):
    """Certify whole intervals of multiplicities by a determinant bound for each mark."""
    checks = 0
    primes = [1+2*k*p*p for k in range(1,200) if isprime(1+2*k*p*p)][:5]
    assert len(primes) == 5 and p > 12
    for ell in primes:
        g = pow(int(primitive_root(ell)), (ell-1)//p, ell)
        assert g != 1 and pow(g,p,ell) == 1
        lo = 1
        while lo <= max_exponent:
            hi = min((p*lo-1)//12,max_exponent)
            power = 12*hi+1
            assert hi >= lo and power <= p*lo
            prime = fmpz(ell)
            modulus = prime**power
            bound_squared = prime**(12*hi)
            z, precision = fmpz(g), 1
            while precision < power:
                precision = min(2*precision,power)
                m = prime**precision
                z = z*(1-(pow(z,p,m)-1)*pow(fmpz(p),-1,m)) % m
            assert pow(z,p,modulus) == 1 and z % ell == g
            # Inverse marks interchange the two coordinates, so test one of each pair.
            for j in range(1,(p+1)//2):
                root = pow(z,j,modulus)
                basis = fmpz_mat([[modulus,0],[-root,1]]).lll()
                squared = basis[0,0]**2 + basis[0,1]**2
                assert all((basis[i,0] + root*basis[i,1]) % modulus == 0 for i in range(2))
                assert abs(basis.det()) == modulus
                assert squared > 2*bound_squared
                assert modulus**2 > 2*bound_squared*squared
                checks += 1
            lo = hi+1
    return checks


if __name__ == "__main__":
    for ceiling in (45, 75, 120):
        data = primes_and_digits(ceiling)
        rows = directed_table(data)
        groups = example(data, rows)
        if groups:
            break
    assert groups
    print("Three groups:", [[data[i][0] for i in group] for group in groups])
    products = []
    for source in groups:
        i, j = source
        base = -data[i][3] * pow(data[j][3], -1, 5) % 5
        observations = [r for target in groups if target != source for r in target]
        exponent = next(v for v in range(base, 25, 5)
                        if all((rows[r][i] + v * rows[r][j]) % 25 for r in observations))
        assert data[i][0] * pow(data[j][0], exponent, 125) % 125 == 1
        products.append(data[i][0] * data[j][0]**exponent)
        print("Source multiplicities:", [1, exponent])
        for target in groups:
            if source != target:
                block = [[rows[r][v] for v in source] for r in target]
                assert all((row[0] + exponent * row[1]) % 5 == 0 and
                           (row[0] + exponent * row[1]) % 25 != 0 for row in block)
                assert any(x % 5 for row in block for x in row)
                print("Directed block:", block)
    powers = [r**5 for r in products]
    powers[2] *= 5
    n = tuple((sum(powers)-v)//2 for v in powers)
    vector = shortest(n)
    bound = int(integer_nthroot(2*min(powers),4)[0])
    assert sum(x*x for x in vector) > 3*bound**2
    print("Cofactor lattice: bound and shortest maximum coordinate in bits:",
          bound.bit_length(), max(map(abs,vector)).bit_length())
    expected = [(13451,138401), (186301,478651), (202201,333451)]
    assert [tuple(data[i][0] for i in group) for group in groups] == expected
    balanced = []
    for source, mult in zip(groups, ((93,46),(66,48),(69,46))):
        root = prod(data[i][0]**e for i,e in zip(source,mult))
        assert root % 125 == 1
        for target in groups:
            if target != source:
                for r in target:
                    value = sum(rows[r][i]*e for i,e in zip(source,mult))
                    assert value % 5 == 0 and value % 25
        balanced.append(root**5)
    balanced[2] *= 5
    a,b,c = balanced
    divisors = (gcd(a+b,a+c)//2,gcd(a+b,b+c)//2,gcd(a+c,b+c)//2)
    assert divisors == (2,3,1) and 6*c < a < 8*c and 6*c < b < 8*c
    assert [v % 3 for v in balanced] == [2,1,2]
    print("Comparable cofactors: gcds",divisors,"; residues at 3:",[v % 3 for v in balanced])
    print("Local gcd checks:",check_gcd_digits(),"; lattice recoveries:",check_lattice(),
          "; modular image points:",check_image())
    print("Quintic plane image sample:",check_quintic_image_equation())
    print("Marked root lifts and bounded fractions:",check_marked_ratios())
    for p in (37,59,157):
        print("Irregular support, exponent ceiling 1000, prime and certified mark intervals:",
              p, check_irregular_support(p,1000))
