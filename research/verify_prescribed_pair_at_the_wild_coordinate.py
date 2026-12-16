"""Real inequalities, primitive local ratios, and the wild group-ring cutoff."""

from math import comb, isqrt
from fractions import Fraction


def valuation(x, q):
    assert x
    k = 0
    while x % q == 0:
        x //= q
        k += 1
    return k


def real_checks():
    count = 0
    for p in (5, 7, 59, 101):
        for x in range(1, 21):
            for y in range(1, 21):
                # H=(x^p+y^p)^(1/p). These integer inequalities certify both
                # H^2 <= x^2+y^2 and x+y < 2H for the two real sign cases.
                hp = x**p+y**p
                assert (x*x+y*y)**p >= hp**2
                assert max(x, y)**p < hp < (x+y)**p < 2**p*hp
                # Opposite-sign a,b give |a+b|<|c|.
                if x != y:
                    assert abs(x-y)**p < abs(x**p-y**p)
                # For the central pair, u=b0/H and y0^p=1-u^p. Raising to
                # the p-th power keeps this product bound entirely rational.
                u = Fraction(x, x+y)
                need = 1/(1-u+u*u)-u
                assert need**p <= (1-u**p)**2
                count += 1
    return count


def local_case(p, n, q, generator, k, unit):
    """Lift the actual Fermat equation with c=q^k*unit and select one root."""
    digits = p*k+3
    modulus = q**digits
    assert (q-1) % n == 0 and n % p == 0
    root = pow(generator, (q-1)*q**(digits-1)//n, modulus)
    assert pow(root, n, modulus) == 1 and pow(root, n//p, q) != 1
    c = q**k*unit
    a = 1
    # On principal q-units the group exponent divides q^digits.
    b = -pow(1+c**p, pow(p, -1, modulus), modulus)
    assert (a**p+pow(b, p, modulus)+pow(c, p, modulus)) % modulus == 0
    s = a+b+c
    assert valuation(a+b, q) == p*k and valuation(s, q) == k
    # Model the lifted roots with the common local unit g=1.
    for i, j in ((a, b), (b, a)):
        left = i*i-j*c
        right = i*i+i*c+c*c
        assert left-right == -s*c
        x = root*pow(left, pow(n, -1, modulus), modulus) % modulus
        y = pow(right, pow(n, -1, modulus), modulus)
        assert pow(x, n, modulus) == left % modulus
        assert pow(y, n, modulus) == right % modulus
        ratio = x*pow(y, -1, q) % q
        assert pow(ratio, n, q) == 1 and pow(ratio, n//p, q) != 1
        # Removing the nontrivial root of unity gives the exact principal gap.
        first = pow(x*pow(root, -1, modulus), n//p, modulus)
        second = pow(y, n//p, modulus)
        assert valuation((first-second) % modulus, q) == 2*k
    mid_c, quad_c = c*c-a*b, a*a+a*b+b*b
    assert mid_c-quad_c == s*(c-a-b)
    central_x = root*pow(mid_c, pow(n, -1, modulus), modulus) % modulus
    central_y = pow(quad_c, pow(n, -1, modulus), modulus)
    assert pow(central_x, n, modulus) == mid_c % modulus
    assert pow(central_y, n, modulus) == quad_c % modulus
    assert pow(central_x*pow(central_y, -1, q), n//p, q) != 1
    m = -s*c
    munit = m//q**(2*k) % q
    assert pow(munit, (q-1)//p, q) == pow(unit, 2*(q-1)//p, q)
    central_unit = s*(c-a-b)//q**(2*k) % q
    assert pow(central_unit, (q-1)//p, q) == pow(munit, (q-1)//p, q)
    if k % p:
        return "ramified"
    if pow(munit, (q-1)//p, q) == 1:
        return "split"
    return "inert"


def group_ring_and_wild():
    count = 0
    for p in (5, 7, 59, 101):
        terminal = [(-1)**(p-2-j)*comb(p-2, j) if j <= p-2 else 0
                    for j in range(p)]
        # J sends sigma to sigma^{-1}; the all-ones norm kills [z].
        assert len({(terminal[j]+terminal[-j % p]) % p for j in range(p)}) == 1
        for j in range(p):
            def term(n):
                return (-1)**(n-j)*comb(n, j) if j <= n else 0
            assert (j+term(p-2)+term(p-1)) % p == 0
        if p < 59:
            continue
        for h in range(3, p+1):
            j0 = max(1, (p*p-2*h*p+2*h)//p+1)
            assert j0*p+2*h*(p-1) > p*p
            assert j0 == 1 or (j0-1)*p+2*h*(p-1) <= p*p
            assert p-1-j0 >= 4
            count += 1
    return count


def terminal_radical_identity():
    """Compare D and w after reduction at split primes, for every local root."""
    configs = [(26, 1, 5), (126, 1, 5), (50, 1, 7), (717955585126, 1, 5),
               (17, 2, 5), (9, 2, 7), (1+59**5, 1, 59)]
    places = roots = nontrivial = 0
    for a, b, p in configs:
        candidates = (3541, 7789, 11329, 13099, 50387) if p == 59 else range(11, 2000)
        for q in candidates:
            if (q-1) % p or any(q % i == 0 for i in range(2, isqrt(q)+1)):
                continue
            m = (pow(a, p, q)-pow(b, p, q)) % q
            if (a*b*m) % q == 0 or pow(m, (q-1)//p, q) != 1:
                continue
            base = next(v for v in range(2, q) if pow(v, (q-1)//p, q) != 1)
            zeta = pow(base, (q-1)//p, q)
            alpha = next(v for v in range(1, q) if pow(v, p, q) == m)
            principal = 1
            for j in range(1, p):
                principal = principal*pow(a-pow(zeta, j, q)*b, j, q) % q
            places += 1
            nontrivial += int(pow(principal, (q-1)//p, q) != 1)
            weighted = []
            for i in range(p):
                value = 1
                for j in range(1, p):
                    value = value*pow(a-pow(zeta, (i+j) % p, q)*alpha, j, q) % q
                assert pow(value*principal, (q-1)//p, q) == 1
                weighted.append(value)
                roots += 1
            for i, value in enumerate(weighted):
                ratio = (a-pow(zeta, i, q)*alpha)*pow(b, -1, q)
                assert weighted[(i+1) % p] == value*pow(ratio, p, q) % q
    assert places > 0 and nontrivial > 0
    return places, roots, nontrivial


def main():
    kinds = {"ramified": 0, "inert": 0, "split": 0}
    for p, n, q, gen in ((5, 5, 11, 2), (5, 25, 101, 2),
                         (7, 7, 29, 2), (59, 59, 709, 2)):
        cases = [(1, 1), (2, gen)]
        if p <= 7:
            cases.extend([(p, 1), (p, gen)])
        for k, unit in cases:
            kinds[local_case(p, n, q, gen, k, unit)] += 1
    print("exact real comparisons:", real_checks())
    print("lifted local Fermat configurations:", kinds)
    print("minimal wild cutoffs checked:", group_ring_and_wild())
    print("terminal identity (split places, roots, nontrivial classes):",
          terminal_radical_identity())


if __name__ == "__main__":
    main()
