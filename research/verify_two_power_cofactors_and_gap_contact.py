"""Independent local Fermat lifts and real checks for the two cofactor criterion."""

from fractions import Fraction
from itertools import permutations
from math import isqrt

import mpmath as mp
from sympy import isprime, nthroot_mod, primitive_root

from verify_second_case_sixth_order_contact_at_three_and_p import (
    principal_root,
    valuation,
)


def quadratic_bases(a, b, c):
    return a*a-b*c, a*a+a*c+c*c, b*b-a*c, b*b+b*c+c*c


def local_point(p, q, k, coefficient):
    wild = int(q == p)
    assert wild or (q-1) % p
    a, c = 1, coefficient*q**k
    gap_order = 2*k-wild
    root_ratio_order = k-2 if wild else k+int(q == 2)+valuation(p-1, q)
    root_digits = root_ratio_order+3
    quotient_digits = root_digits+wild
    base_root_digits = gap_order+quotient_digits
    b_digits = max(base_root_digits+wild, p*k+2)
    b = -principal_root(1+c**p, p, q, b_digits)
    assert valuation(a+b, q) == p*k-wild
    assert (a**p+b**p+c**p) % q**(b_digits+wild) == 0
    raw = quadratic_bases(a, b, c)
    assert raw[0]-raw[1] == raw[2]-raw[3] == -(a+b+c)*c
    roots = [principal_root(x, p, q, base_root_digits) for x in raw]
    gaps = [roots[i]-roots[i+1] for i in (0, 2)]
    assert all(valuation(x, q) == gap_order for x in gaps)
    units = [x//q**gap_order for x in gaps]
    modulus = q**quotient_digits
    quotient = units[0]*pow(units[1], -1, modulus) % modulus
    assert valuation(quotient-1, q) == root_ratio_order+wild
    eta = principal_root(quotient, p, q, root_digits)
    order = valuation(eta-1, q)
    assert order == root_ratio_order
    assert gap_order+p*order == (
        (p+2)*k-2*p-1 if wild
        else (p+2)*k+p*(valuation(p-1, q)+int(q == 2))
    )


def real_point(p, a, b, c):
    size = max(abs(a), abs(b))
    total = a+b+c
    raw = quadratic_bases(a, b, c)
    bmin = 1-mp.power(2, -mp.mpf(2)/p)
    assert min(raw) >= bmin*size**2*(1-mp.eps*100)
    assert 1/p <= bmin and 0 < abs(total) < abs(c)
    roots = [mp.root(x, p) for x in raw]
    # The homogeneous geometric sum avoids cancellation for nearby endpoints.
    def divided_difference(i):
        x, y = roots[i:i+2]
        return mp.fsum(x**(p-1-j)*y**j for j in range(p))

    gaps = [abs(total*c)/divided_difference(i) for i in (0, 2)]
    # Close pairs need only the real inequality; equality at a=b is excluded.
    factor = -mp.expm1(mp.log(min(gaps)/max(gaps))/p)
    assert 0 < factor < 1
    assert factor <= (p-1)*mp.log(4/bmin)/(p*p)
    gap_bound = size**(mp.mpf(2)/p)*abs(total*c)/size**2
    ratio_bound = abs(total*(a-b))/size**2
    assert max(gaps) <= gap_bound
    assert factor <= min(1, ratio_bound)
    actual = max(gaps)*factor**p
    assert 0 < actual <= gap_bound*min(1, ratio_bound)**p


def tame_lift(target, p, q, residue, digits):
    """Simple-root Hensel lift, retaining the chosen residue."""
    x, place = residue % q, q
    assert pow(x, p, q) == target % q
    inv_derivative = pow(p*pow(x, p-1, q), -1, q)
    for _ in range(1, digits):
        error = (target-pow(x, p, place*q)) % (place*q)
        assert error % place == 0
        x += place*((error//place)*inv_derivative % q)
        place *= q
    assert pow(x, p, place) == target % place
    return x


def difference_prime(p, q, c0, s):
    """Lift a=b mod q**s, with split phases and the case q divides both gaps."""
    assert isprime(q) and q != p and pow(c0, p, q) == q-2
    a, b = 1, 1+q**s
    digits = s+10
    c = tame_lift(-1-b**p, p, q, c0, digits)
    raw = quadratic_bases(a, b, c)
    assert (a**p+b**p+c**p) % q**digits == 0
    assert raw[0]-raw[2] == raw[1]-raw[3] == (a+b+c)*(a-b)
    alpha = int(nthroot_mod(raw[0] % q, p, q))
    beta = int(nthroot_mod(raw[1] % q, p, q))
    split = (q-1) % p == 0
    zeta = pow(int(primitive_root(q)), (q-1)//p, q) if split else 1
    if split:
        assert pow(2, (q-1)//p, q) == 1
    root_residues = ((1, 1), (zeta, 1), (1, zeta),
                     (zeta, zeta), (zeta, zeta*zeta % q)) if split else ((1, 1),)
    cases = [0, 0, 0]
    for phase_a, phase_b in root_residues:
        residues = alpha, beta, alpha*phase_a % q, beta*phase_b % q
        roots = [tame_lift(z, p, q, r, digits) for z, r in zip(raw, residues)]
        A, B, C, D = roots
        if phase_a != 1 or phase_b != 1:
            # At least one of the two cross ratios already has exact order p.
            phases = A*pow(C, -1, q) % q, B*pow(D, -1, q) % q
            assert any(x != 1 and pow(x, p, q) == 1 for x in phases)
            cases[0] += 1
            continue
        gap1, gap2 = A-B, C-D
        lost = valuation(gap1, q)
        assert valuation(gap2, q) == lost and digits-lost > s
        modulus = q**(digits-lost)
        gap_ratio = (gap1//q**lost)*pow(gap2//q**lost, -1, modulus) % modulus
        assert (gap_ratio-1) % q**s == 0
        for phase in ((1, zeta) if split else (1,)):
            eta = tame_lift(gap_ratio, p, q, phase, digits-lost)
            if phase == 1:
                assert (eta-1) % q**s == 0
                cases[2] += 1
            else:
                assert eta % q != 1 and pow(eta, p, q) == 1
                cases[1] += 1
    return cases, (raw[0]-raw[1]) % q == 0


def direction_boxes():
    # The logarithmic numerical comparison in section 3, kept rational.
    p = 59
    assert 1-Fraction(4, p)-(1+Fraction(2, p))/17 > Fraction(2, 5)*(2+Fraction(2, 17))
    assert p**3 > 2**17*(1+Fraction(1, p-1)) and (p-1)*2 < p*p
    total = 0
    for d in (1, 2, 3):
        n = p**d
        for slope in (1, 2, p-1, p+1, n-1):
            seen = {}
            found = False
            for i in range(isqrt(n)+1):
                for j in range(isqrt(n)+1):
                    dot = (i+slope*j) % n
                    if dot in seen:
                        first, second = seen[dot]
                        assert (first, second) != (i, j)
                        assert (first-i+slope*(second-j)) % n == 0
                        found = True
                        break
                    seen[dot] = i, j
                if found:
                    break
            assert found
            total += 1
    return total


def main():
    wild = tame = real = 0
    for p in (59, 61, 73, 109):
        for k in (3, 4, 5):
            for coefficient in (1, p+1):
                local_point(p, p, k, coefficient)
                wild += 1
        for q in (2, 3, 5, 7, 11, 13):
            for k in (1, 2, 4):
                for coefficient in (1, q+1):
                    local_point(p, q, k, coefficient)
                    tame += 1
    mp.mp.dps = 220
    for p in (59, 61, 73, 109):
        for x, y in ((7, 6), (31, 30), (5, 3), (17, 6), (36, 5)):
            x, y = mp.mpf(x), mp.mpf(y)
            largest = mp.root(x**p+y**p, p)
            for a, b, c in permutations((x, y, -largest)):
                real_point(p, a, b, c)
                real += 1
    print(f"exact wild points: {wild}; exact tame points: {tame}")
    print(f"real Fermat configurations checked: {real}")
    tally, shared = [0, 0, 0], 0
    for p, q, c0 in ((59, 2296163, 262244), (61, 5678003, 2888328),
                     (61, 5, 3), (73, 7, 5)):
        for s in (1, 2, 4):
            cases, shared_gap = difference_prime(p, q, c0, s)
            tally = [a+b for a, b in zip(tally, cases)]
            shared += shared_gap
    print(f"coordinate-difference tests: cross={tally[0]}, new ratio={tally[1]}, "
          f"full prime power divides gap={tally[2]}; primes dividing m: {shared} configurations")
    print(f"projective boxes through depth three: {direction_boxes()}")


if __name__ == "__main__":
    main()
