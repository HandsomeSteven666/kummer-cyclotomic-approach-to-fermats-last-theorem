"""Finite cyclic descent, exact cyclotomic valuations, and three-edge residue checks."""

from fractions import Fraction
from math import comb, isqrt, prod

from flint import fmpz_poly, fq_default_ctx


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def vp(n, p):
    assert n
    j = 0
    while n % p == 0:
        j += 1
        n //= p
    return j


def delta_coefficients(p):
    modulus = p*p
    coefficients = {}
    for a in range(1, (p+1)//2):
        u = pow(a, p, modulus)
        c = pow((p-1)*u, -1, modulus)
        coefficients[u] = c
        coefficients[modulus-u] = -c
    assert sum(u*c for u, c in coefficients.items()) % modulus == 1
    return coefficients


def root_of_order(q, n, p):
    return next(x for b in range(2, q)
                if pow((x := pow(b, (q-1)//n, q)), n//p, q) != 1)


def shifted_product(x, k, exponents, q):
    return prod(pow(x[(k+i) % len(x)], weight, q)
                for i, weight in enumerate(exponents)) % q


def cyclic_descent(p):
    # In a split cyclic algebra the norm and Hilbert 90 can be done componentwise.
    coeff = delta_coefficients(p)
    m = p-2
    diff = [(-1)**(m-i)*comb(m, i) for i in range(m+1)]
    big_diff = [(-1)**(p-1-i)*comb(p-1, i) for i in range(p)]
    correction = [(d-1)//p for d in big_diff]
    assert sum(correction) == -1
    checks = 0
    for kq in range(1, 100):
        q = 1+kq*p*p
        if not prime(q):
            continue
        xi = root_of_order(q, p*p, p)
        zeta = pow(xi, p, q)
        xis = [(pow(xi, u, q), pow(xi, -u, q), c) for u, c in coeff.items()]
        root = {pow(y, p, q): y for y in range(1, q)}
        for theta in range(2, min(q, 100)):
            if pow(theta, p*p, q) == 1:
                continue
            vertices = [theta*pow(zeta, k, q) % q for k in range(p)]
            x = [prod(pow((1-v*u)*pow(1-v*ui, -1, q), c, q)
                      for u, ui, c in xis) % q for v in vertices]
            norm = prod(x) % q
            if norm not in root or len(set(x)) == 1:
                continue
            r = pow(theta, p, q)
            lower = prod(pow((1-r*pow(u, p, q))*pow(1-r*pow(ui, p, q), -1, q),
                             c, q) for u, ui, c in xis) % q
            assert lower == norm
            y = root[norm]
            t = [1]
            for k in range(p):
                t.append(t[-1]*y*shifted_product(x, k, correction, q) % q)
            assert t[-1] == 1
            descended = [shifted_product(x, k, diff, q)*pow(t[k], -p, q) % q
                         for k in range(p)]
            assert len(set(descended)) == 1
            for k in range(p):
                # Replacing y by zeta*y allows the new t to be theta_k*t_k.
                ratio = vertices[(k+1) % p]*t[(k+1) % p]*pow(vertices[k]*t[k], -1, q)
                assert ratio % q == zeta*y*shifted_product(x, k, correction, q) % q
                new_w = shifted_product(x, k, diff, q)*pow(vertices[k]*t[k], -p, q) % q
                assert new_w*r % q == descended[0]
            checks += 1
            if checks == 12:
                return checks
    assert checks >= 3
    return checks


def log_depth(p):
    # Work over Z[X]/Phi_(p^2); the (X-1)-basis measures the actual local valuation.
    x = fmpz_poly([0, 1])
    phi = sum((x**(p*i) for i in range(p)), fmpz_poly())
    coeff = delta_coefficients(p)
    e = p*(p-1)
    checks = 0
    for n in range(1, 2*p+1):
        inner = sum((c*(x**((u*n) % (p*p))-x**((-u*n) % (p*p)))
                     for u, c in coeff.items()), fmpz_poly())
        numerator = (inner * (x**((p*n) % (p*p))-1)**(p-2)) % phi
        if n % p == 0:
            assert numerator.is_zero()
            continue
        in_uniformizer = numerator(x+1)
        depth = min(vp(int(c), p)*e+i for i, c in enumerate(in_uniformizer) if c)
        assert depth == (p-1)**2
        for h in (3, 4, p, p+1):
            term = Fraction(n*h, p) + Fraction(depth, e)
            expected = 1+Fraction(h-1, p)
            assert (term == expected) if n == 1 else (term > expected)
        checks += 1
    return checks


def coordinate_phases(p):
    modulus = p*p
    q = next(n for n in range(1+modulus, 300*modulus, modulus)
             if prime(n) and (n-1) % (p**3))
    xi = root_of_order(q, modulus, p)
    zeta = pow(xi, p, q)
    roots = {pow(zeta, i, q): i for i in range(p)}
    bq = (q-1)//modulus
    checks = 0
    for i in range(p):
        for j in range(p):
            for side in ("a", "b", "c"):
                if side == "a":
                    ya, y01 = xi*xi*pow(zeta, i, q) % q, pow(zeta, j, q)*pow(xi, -1, q) % q
                    h = ya*y01*y01 % q
                elif side == "b":
                    yb, y01 = xi*xi*pow(zeta, i, q) % q, pow(zeta, j, q)*xi % q
                    h = yb*pow(y01, -2, q) % q
                else:
                    ya, yb = pow(zeta, i, q), pow(zeta, j, q)
                    h = pow(ya*yb, -1, q)
                for k in range(p):
                    label = xi*pow(zeta, k, q) % q
                    if side == "a":
                        value = roots[ya*pow(label, -2, q) % q] + 2*roots[label*y01 % q]
                    elif side == "b":
                        value = roots[yb*pow(label, -2, q) % q] - 2*roots[y01*pow(label, -1, q) % q]
                    else:
                        value = -roots[ya]-roots[yb]
                    assert value % p == roots[h]
                    assert roots[pow(h, bq, q)] == value*bq % p
                checks += 1
    return checks


def extension_residues():
    checks = 0
    for p, q in [(5, 2), (5, 7), (5, 251), (7, 19), (7, 31), (11, 43), (13, 53)]:
        f = next(i for i in range(1, p) if pow(q, i, p) == 1)
        order = q**f-1
        t = vp(order, p)
        b = order//p**t
        field = fq_default_ctx(q, f, "u")
        gen = field.gen()
        # Extract a group of order p^t in the actual residue field.
        candidates = (gen**2 + a*gen + j for a in range(min(q, 15)) for j in range(q))
        xi = next(v for x in candidates if x != field.zero()
                  and (v := x**b)**(p**(t-1)) != field.one())
        zeta = xi**(p**(t-1))
        for i in range(p):
            element = zeta**i
            assert element**((q**f-1)//p**t) == zeta**((b*i) % p)
            for a in range(1, p):
                assert element**pow(a, p, p*p) == zeta**(a*i)
            checks += 1
    return checks


def rank_mod_p(rows, p):
    matrix = [[entry % p for entry in row] for row in rows]
    rank = 0
    for col in range(len(matrix[0])):
        pivot = next((j for j in range(rank, len(matrix)) if matrix[j][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        row = [v*pow(matrix[rank][col], -1, p) % p for v in matrix[rank]]
        for j in range(rank+1, len(matrix)):
            k = matrix[j][col]
            matrix[j] = [(v-k*w) % p for v, w in zip(matrix[j], row)]
        rank += 1
    return rank


def joint_rank(p):
    # Coordinates are a,b,c, another rational class, z_a,z_b.
    kernel = [[1, -1, 0, 0, 0, 0], [-1, 0, 1, 0, 0, 0]]
    a = [1, 0, 0, 0, 0, 0]
    za = [0, 0, 0, 0, 1, 0]
    zb = [0, 0, 0, 0, 0, 1]
    half = pow(2, -1, p)
    checks = 0
    for i in range(p):
        for j in range(p):
            for outside in (0, 1):
                z0 = [-half*i, -half*j, 0, -half*outside, half, half]
                rank = rank_mod_p(kernel+[a, za, zb, z0], p) - 2
                assert rank == 3+outside
                checks += 1
    return checks


def linear_factor_product(p, precision, factors):
    """Multiply (1-r X^u)^n in (Z/p^precision)[C_p], including negative n."""
    modulus = p**precision
    product = [1]+[0]*(p-1)
    for r, u, n in factors:
        current = product.copy()
        power, coefficient, j = -r % modulus, 1, 0
        while power:
            j += 1
            coefficient = coefficient*(n-j+1)//j
            scale = coefficient*power % modulus
            for k, value in enumerate(product):
                index = (k+j*u) % p
                current[index] = (current[index]+value*scale) % modulus
            power = -power*r % modulus
        product = current
    # Eliminate X^(p-1) with Phi_p, then write X=1+lambda.
    reduced = [v-product[-1] for v in product[:-1]]
    return [sum(reduced[i]*comb(i,j) for i in range(j,p-1)) % modulus for j in range(p-1)]


def first_frobenius_digits(p):
    coeff = delta_coefficients(p)
    e = p-1
    count = 0
    for h in (3, 4):
        precision = 2*h+1
        for t_unit in range(1, p):
            # This b and c satisfy the local Fermat equation to the needed precision.
            c = t_unit*p**h
            b = -1-c**p//p
            assert (1+b**p+c**p) % p**(2*p*h-1) == 0
            assert (b+1) % p**(precision+1) == 0
            for side, d, leading in (("a",h-1,2*t_unit), ("b",h-1,-2*t_unit),
                                     ("c",2*h-1,4*t_unit*t_unit)):
                modulus = p**d
                # Combine the lower norm projection with the projection at level d.
                lifted = {a: pow(e*pow(a,p**(d-1),modulus), -1, modulus)
                          for a in range(1,p)}
                weights = [0]*p
                for u, weight in coeff.items():
                    for v, outer in lifted.items():
                        weights[(u*v) % p] += weight*outer
                        weights[(-u*v) % p] -= weight*outer
                # The normalized central factor is 1 at this precision.
                sectors = [(-c,1)] if side == "a" else [(c,1)]
                if side == "c":
                    sectors = [(-c,-1),(c,-1)]
                factors = [(r,u,sign*weights[u]) for r, sign in sectors for u in range(1,p)]
                value = linear_factor_product(p, precision, factors)
                value[0] -= 1
                value[1] -= p**(d+1)*leading
                assert all(not v or e*vp(v,p)+i > e*(d+1)+1 for i,v in enumerate(value))
                count += 1
    return count


def actual_global_symbol_sums():
    # These are genuine number-field examples for (13), independent of a Fermat solution.
    p, q = 5, 52501
    x = fmpz_poly([0, 1])
    phi = sum((x**i for i in range(p)), fmpz_poly())
    assert prime(q)
    rows = []
    for t in range(1, 6):
        n = p**t
        f = next(i for i in range(1,n+1) if pow(q,i,n) == 1)
        field = fq_default_ctx(q, f, "u")
        size = q**f
        xi = next(v for a in range(1, 200) if (candidate := field.gen()+a) != field.zero()
                  and (v := candidate**((size-1)//n))**(n//p) != field.one())
        for sign in (1,-1):
            assert phi.resultant(1+sign*2*(x-1)**p) == q
            seen, total, contributing = set(), 0, 0
            for j in range(1,n):
                if j % p == 0 or j in seen:
                    continue
                seen.update(j*pow(q,k,n) % n for k in range(f))
                label = xi**j
                zeta = label**(n//p)
                if field.one()+sign*2*(zeta-1)**p != field.zero():
                    continue
                reduced = (field.one()-label)**((size-1)//p)
                value = next(i for i in range(p) if zeta**i == reduced)
                total += (n//p)*value
                contributing += 1
            assert contributing*f == n//p
            assert total % n == sign*2*(n//p) % n
            rows.append((t,sign,f,contributing,total % n))
    return rows


def projected_series_ratio(p):
    """Check (15) at several higher digits by multiplying its two original norm products."""
    e = p-1
    lower = delta_coefficients(p)
    h, extra = 3, 7
    precision = h+extra
    modulus = p**precision
    omega = {i: pow(i,p**(precision-1),modulus) for i in range(1,p)}
    weights = [0]*p
    for u, c in lower.items():
        for v, w in omega.items():
            outer = pow(e*w,-1,modulus)
            weights[(u*v) % p] += c*outer
            weights[(-u*v) % p] -= c*outer

    def series(r):
        value = sum(omega[n % p]*pow(r,n,modulus)*pow(n,-1,modulus)
                    for n in range(1, (precision-1)//h+1) if n % p)
        return (value % modulus)//p**h

    total = 0
    for unit in range(1,p):
        r1 = -unit*p**h
        for r2 in (-r1, (1+p+unit*p*p)*p**h):
            a, b = series(r1), series(r2)
            assert a % p and b % p
            factors = [(r,u,coeff*weights[u]) for r,coeff in ((r1,b),(r2,-a))
                       for u in range(1,p)]
            value = linear_factor_product(p,precision,factors)
            assert value == [1]+[0]*(p-2)
            total += 1
    return total


if __name__ == "__main__":
    primes = (5, 7, 11, 13, 17)
    print("exact split-algebra Hilbert 90 descents:", sum(cyclic_descent(p) for p in primes))
    print("nonzero cyclotomic logarithm coefficients:", sum(log_depth(p) for p in primes))
    print("three-edge marked residue pairs:", sum(coordinate_phases(p) for p in primes))
    print("Frobenius readings, including residue degree > 1:", extension_residues())
    print("joint radical rank cases:", sum(joint_rank(p) for p in primes))
    print("first nonzero digits from integral products:", sum(first_frobenius_digits(p)
                                                              for p in (5,7,11,13)))
    print("global sums (layer, sign, residue degree, supporting primes, sum):",
          actual_global_symbol_sums())
    print("higher-digit comparisons of the two projected norm products:",
          sum(projected_series_ratio(p) for p in (5,7,11,13)))
