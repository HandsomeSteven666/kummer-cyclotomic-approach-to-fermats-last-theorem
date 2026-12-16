"""Check the odd log coordinates, actual Jacobi primes, and three-slope minors."""

from math import prod

from flint import fmpz, fmpz_mod_poly_ctx

from verify_first_case_weight_one_zeros import exact_log_moment, order_p
from verify_marked_layer_reciprocity import primitive_root_of_order


def jacobi_coefficients(p, q, z):
    logs = {pow(z, i, q): i for i in range(p)}
    counts = [0]*p
    for x in range(2, q):
        term = x*(1-x) % q
        counts[logs[pow(term, (q-1)//p, q)]] += 1
    for u in range(1, p):
        value = sum(c*pow(z, u*j, q) for j, c in enumerate(counts)) % q
        assert (value == 0) == (2*u < p)
    return counts, logs


def projected_log_of_unit(p, polynomial, weight, digits=3):
    # x(z)^p/x(1)^p is 1 modulo p in the integral group ring.
    modulus = p**digits
    lifted = fmpz_mod_poly_ctx(p*modulus)
    z = lifted.gen()
    raised = lifted(polynomial).pow_mod(p, z**p-1)
    raised *= pow(sum(polynomial), -p, p*modulus)
    numerator = [int((raised-1)[i]) for i in range(p)]
    assert all(a % p == 0 for a in numerator)
    ring = fmpz_mod_poly_ctx(modulus)
    relation = ring.gen()**p-1
    g = ring([a//p for a in numerator])
    weights = [0]+[pow(j, weight*p**(digits-1), modulus) for j in range(1, p)]
    result = 0
    term = ring.one()
    for n in range(1, 2*digits+3):
        term = (term*g) % relation
        v = order_p(n, p)
        if n-1-v < digits:
            scale = (-1)**(n+1)*p**(n-1-v)*pow(n//p**v, -1, modulus)
            result += scale*sum(int(c)*w for c, w in zip(term.coeffs(), weights))
    return result % modulus


def actual_ordinary_primes():
    p, k = 37, 5
    half_sum = sum(pow(j, -k*p*p, p**3) for j in range(1, (p+1)//2)) % p**3
    assert order_p(half_sum, p) == 1
    rows = []
    for q in range(1+2*p, 2000, 2*p):
        if not fmpz(q).is_prime():
            continue
        base = primitive_root_of_order(q, p, p)
        for orientation in (1, 2, 3):
            z = pow(base, orientation, q)
            counts, logs = jacobi_coefficients(p, q, z)
            coordinate = projected_log_of_unit(p, counts, k)
            ordinary = coordinate*pow(half_sum//p, -1, p) % p
            unit = 1
            for j in range(1, (p+1)//2):
                exponent = (1-j)*pow(2, -1, p) % p
                circular = pow(z, exponent, q)*(1-pow(z, j, q))*pow(1-z, -1, q) % q
                unit = unit*pow(circular, pow(j, -(p-k), p), q) % q
            symbol = logs[pow(unit, (q-1)//p, q)]
            rows.append((q, orientation, ordinary, symbol))
    scales = {a*pow(b, -1, p) % p for _, _, a, b in rows if b}
    assert len(scales) == 1 and 0 not in scales
    assert all((a == 0) == (b == 0) for _, _, a, b in rows)
    return rows, scales.pop()


def projected_slopes():
    checks = sixth = zeros = 0
    for p in (11, 13, 19, 31, 37, 43, 59, 67):
        modulus = p**4
        for y in range(2, p):
            eta = pow(y, p**3, modulus)
            for k in range(3, p-1, 2):
                f = exact_log_moment(p, eta, 4, k)
                moment = -2*sum(pow(j, k-1, p)*pow(y, j, p) for j in range(1, p))
                assert (f*(1-y)-moment) % p == 0
                if k in (3, 5):
                    extra = 1 if k == 3 else y*y+10*y+1
                    assert (f*(1-y)**k+2*y*(1+y)*extra) % p == 0
                    direct = projected_log_of_unit(p, [1, -eta], k, 4)
                    assert f == 2*direct % modulus
                if (y*y-y+1) % p == 0:
                    cubic = exact_log_moment(p, eta**2 % modulus, 4, k)
                    factor = (1+pow(2, k*p**3, modulus)) % modulus
                    assert f == factor*cubic % modulus
                    if factor % p == 0:
                        assert factor == 0 and f == 0
                        zeros += 1
                    sixth += 1
                checks += 1
    return checks, sixth, zeros


def slope_minors():
    count = 0
    for p in (11, 13, 17, 19, 23, 37, 59, 67, 97, 181):
        for u in range(1, p-1):
            slopes = [-pow(u, -1, p), u*pow(u+1, -1, p), 1+u]
            rows = [[-sum(pow(n, k-1, p)*pow(y, n, p) for n in range(1, p))*
                    pow(1-y, -1, p) % p for y in slopes] for k in (3, 5, 7)]
            a, b, c = rows
            det = sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])
                      for i in range(3)) % p
            d = (u-1)*(u+2)*(2*u+1)
            q = u*u+u+1
            expected = 4320*d*d*q**3*pow(u*(1+u), -4, p) % p
            assert det == expected
            if not det:
                assert (d*q) % p == 0
            else:
                assert any(prod(rows[i][cols[i]] for i in range(3)) % p
                           for cols in ((0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)))
            count += 1
    return count


if __name__ == "__main__":
    rows, factor = actual_ordinary_primes()
    print("Actual Q(zeta_37) prime ideals, (q, mark, numerator of Lambda_5 with denominator 37, unit symbol):",
          len(rows), rows[:6], "common factor", factor)
    print("Odd logarithms, sixth-root identities, exact zero factors:", projected_slopes())
    print("Three-edge determinants:", slope_minors())
