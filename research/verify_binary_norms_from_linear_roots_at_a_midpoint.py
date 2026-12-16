"""Check the diagonal local criteria and lift Fermat models at a midpoint."""

from itertools import product
from math import gcd

from flint import fmpz, fmpz_poly


def valuation(number, prime):
    assert number
    exponent = 0
    while number % prime == 0:
        number //= prime
        exponent += 1
    return exponent


def has_order(value, order, prime):
    return pow(value, order, prime) == 1 and all(
        pow(value, order // int(factor), prime) != 1
        for factor, _ in fmpz(order).factor()
    )


def finite_field_tests():
    checks = 0
    for p, q in [(5, 31), (5, 151), (7, 43), (7, 1471)]:
        assert fmpz(q).is_prime()
        lam = valuation(q - 1, p)
        t = next(a for a in range(1, q) if has_order(a, 3 * p, q))
        subgroup = {a for a in range(1, q) if pow(a, (q-1)//p**lam, q) == 1}
        subgroup.add(0)
        predicted = {(u-t*w) % q for u, w in product(subgroup, repeat=2) if u or w}
        assert 0 not in predicted
        for n in range(1, lam + 3):
            powers = [pow(a, p**n, q) for a in range(q)]
            if n < lam:
                assert t in powers
                continue
            values = {(u-t*w) % q for u, w in product(powers, repeat=2) if u or w}
            assert values == predicted
            checks += q - 1
    return checks


def finite_ring_tests():
    # Enumerate all affine values modulo q^2. A primitive pair has a unit
    # difference when t is not an Nth power, and every represented unit
    # residue class lifts to every one of its q possible next digits.
    checks = 0
    for p, q, t in [(5, 31, 7), (7, 43, 9)]:
        assert has_order(t, 3*p, q)
        for n in [1, 2]:
            modulus = q*q
            powers = {pow(a, p**n, modulus) for a in range(modulus)}
            values = {(u-t*w) % modulus for u, w in product(powers, repeat=2)}
            residue = {a % q for a in values if a % q}
            predicted = {a for a in range(modulus) if a % q in residue} | {0}
            assert values == predicted
            checks += modulus
    return checks


def lift_pair(p, q, tau, d, midpoint_unit=None):
    target = q**d
    precision = 1
    x, y = tau, pow(tau, -1, q)
    while precision < d+1:
        precision = min(2*precision, d+1)
        modulus = q**precision
        f = (pow(x, p, modulus) + pow(y, p, modulus) + 1) % modulus
        if midpoint_unit is None:
            g = (1-x*y-target) % modulus
            gx, gy = -y, -x
        else:
            wanted = midpoint_unit * target
            g = (1-x*y+wanted*(1+x)*y) % modulus
            gx, gy = -y+wanted*y, -x+wanted*(1+x)
        fx, fy = p*pow(x, p-1, modulus), p*pow(y, p-1, modulus)
        inv = pow(fx*gy-fy*gx, -1, modulus)
        x, y = ((x + (fy*g-gy*f)*inv) % modulus,
                (y + (gx*f-fx*g)*inv) % modulus)
    scale = pow(x+1, -1, modulus)
    a, b, c = x*scale % modulus, y*scale % modulus, scale
    assert (pow(a,p,modulus) + pow(b,p,modulus) + pow(c,p,modulus)) % modulus == 0
    assert (a+c) % modulus == 1 and valuation((c*c-a*b) % modulus, q) == d
    assert has_order(c*pow(b,-1,q) % q, 3*p, q)
    return a, b, c


def local_models():
    samples = [(5,2,26701,17749), (7,2,982843,46999), (7,3,154351,2369),
               (7,4,14333971,7663253), (11,2,1453,1321)]
    count = 0
    for p, lam, q, tau in samples:
        assert fmpz(q).is_prime() and valuation(q-1,p) == lam
        assert has_order(tau,3*p,q)
        for d in [1, p**(lam-1)]:
            a, b, c = lift_pair(p,q,tau,d)
            for value in (p, a+b, p*(a+b)):
                assert pow(value,(q-1)//p,q) == 1
            assert pow(b+c,(q-1)//p**(lam-1),q) == 1
            assert pow(b+c,(q-1)//p**lam,q) != 1
            # Directly find the first incompatible residual field degree.
            first = next(n for n in range(1, 2*lam+1)
                         if pow(q,d,3*p**(n+1)) != 1)
            assert first == lam + valuation(d,p)
            count += 1
    return count


def integer_identities():
    count = 0
    for p, l, m, z in product((5,7), range(-4,5), range(-4,5), range(-5,6)):
        if gcd(l,m) != 1:
            continue
        x, y = l**p-z, m**p-z
        if y:
            assert y*l**p-z*m**p == x*y-z*z
            count += 1
    X = fmpz_poly([0,1])
    assert has_order(5,75,151) and has_order(3276,15,151)
    assert (X**25-3276).resultant(5-X**5) == (-151)**5
    return count


def fixed_prime_tests():
    p, q, tau = 11, 1453, 1321
    subgroup = {pow(a, p*p, q) for a in range(1,q)}
    assert {min(a,q-a) for a in subgroup} == {1,60,497,557,693,694}
    values = {(a-tau*b) % q for a,b in product(subgroup | {0}, repeat=2) if a or b}
    assert len(values) == 168 and 2 not in values and 1 in values
    for e in (1,2):
        d = p**e
        modulus = q**(d+1)
        a,b,c = lift_pair(p,q,tau,d,midpoint_unit=2)
        t = c*pow(b,-1,modulus) % modulus
        t += modulus*((2-t)*pow(modulus,-1,4) % 4)
        u = a*pow(b,-1,modulus) % modulus
        assert t % 4 == 2 and (pow(u,p,modulus)+pow(t,p,modulus)+1) % modulus == 0
        delta = (t*t-u) % modulus
        assert valuation(delta,q) == d and -b*delta % modulus == 2*q**d
        for value in [a+c,b+c,a+b,p*(a+b)]:
            assert pow(value,(q-1)//p,q) == 1
        assert pow(q, d, 3*p**(e+2)) == 1 and pow(q, d, 3*p**(e+3)) != 1
    return len(values)


def fixed_irregular_examples():
    rows = [(37,238207,112278,2,174,166), (59,4386061,1788223,3,1260,1079),
            (67,16968421,10686305,2,3780,2574)]
    for p,q,tau,missing,m,count in rows:
        assert fmpz(q).is_prime() and valuation(q-1,p) == 2 and (q-1)//p**2 == m
        assert has_order(tau,3*p,q)
        third_sum = (tau+pow(tau,-1,q))*pow(1+tau,-1,q) % q
        assert pow(p,(q-1)//p,q) == pow(third_sum,(q-1)//p,q) == 1
        generator = next(pow(a,p**2,q) for a in range(2,q)
                         if has_order(pow(a,p**2,q),m,q))
        subgroup = {pow(generator,j,q) for j in range(m)}
        classes = {1,pow(-tau,m,q)} | {pow(h-tau,m,q) for h in subgroup}
        assert len(classes) == count and pow(missing,m,q) not in classes
    return len(rows)


if __name__ == "__main__":
    print("Finite-field unit residue tests:", finite_field_tests())
    print("Finite-ring residue tests:", finite_ring_tests())
    print("Two-variable Hensel models:", local_models())
    print("Integral identities:", integer_identities(), "and norm resultant verified")
    print("Fixed-prime diagonal image size:", fixed_prime_tests(), "and target lifts verified")
    print("Irregular-exponent fixed-prime certificates:", fixed_irregular_examples())
