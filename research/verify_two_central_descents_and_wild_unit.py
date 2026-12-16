"""Check the exact wild unit directly from p-adic roots and test the two-step criterion."""

from fractions import Fraction
from itertools import product

from verify_second_case_central_root_height_from_marked_high_primes import (
    principal_root, valuation,
)


def residue(q, modulus):
    return q.numerator*pow(q.denominator, -1, modulus) % modulus


def check_direct_local_unit(p, h, unit):
    precision = 6*h+8
    high = p**(precision+3)
    t = p**h*unit
    z = principal_root(1+t**p, p, p, precision+3)
    average_sum = sum(pow(z, j, high) for j in range(p))
    assert average_sum % p == 0
    average = average_sum//p
    u = principal_root(average, p, p, precision)
    m = principal_root(1+t, p, p, precision)
    v = principal_root(z-t, p, p, precision)
    xmod = p**(precision-h+1)
    assert (m-v) % p**(h-1) == 0
    x = ((m-v)//p**(h-1))*u*pow(2*unit, -1, xmod) % xmod
    target = p**(2*h)
    e, c = p-1, (p-1)*(2*p-1)//6
    s = (t//p)**2
    assert valuation(x-1, p) == 2*h-2
    f = ((x-1)//p**(2*h-2))*pow(c*unit**2,-1,target) % target
    phi_sum = sum(pow(x, j, p*target) for j in range(p))
    assert phi_sum % p == 0
    normalized = (average**2 * pow(f,e,target) * pow(phi_sum//p,e,target)
                  * pow(x,-e*(e+3),target)) % target
    gp = Fraction((1-3*p)*(1-4*p),20)
    bp = e*(gp-(Fraction(e,2)+3)*c)
    assert normalized == (1+residue(bp,target)*s) % target
    assert valuation(normalized-1, p) == 2*h-2+(p==11)
    assert residue(bp,p) == 11*pow(30,-1,p) % p
    if p==11:
        assert bp == -2112
    # Compute one slope transition without assuming a second Q_p root exists.
    transition_mod = p**(4*h)
    numerator = (1-pow(x,-p,transition_mod)) % transition_mod
    wild = p**(2*h-1)
    assert numerator % wild == 0
    delta = (numerator//wild)*pow(c*unit**2,-1,target) % target
    slope_coefficient = gp-Fraction((p+1)*c,2)
    assert delta == (1+residue(slope_coefficient,target)*s) % target
    assert valuation(delta-1,p) == 2*h-2
    assert residue(slope_coefficient,p) == -pow(30,-1,p) % p


def check_two_steps():
    for p, k, expected in ((1093,2,606), (3511,1,3409)):
        e = p-1
        target = pow(k,e,p**3)*pow(2,-2*e,p**3) % p**3
        assert target == 1+expected*p*p and expected != 0


def check_local_chain():
    p, depth, steps = 7, 39, 2
    e, c, digits = p-1, 13, 6
    modulus = p**digits
    unit = pow(c, pow(p-2,-1,e*p**(digits-1)),modulus)
    assert pow(unit,p-2,modulus) == c
    for _ in range(steps):
        precision = 3*depth+digits+5
        high = p**(precision+3)
        t = p**depth*unit
        z = principal_root(1+t**p,p,p,precision+3)
        avg = sum(pow(z,j,high) for j in range(p))//p
        u = principal_root(avg,p,p,precision)
        m = principal_root(1+t,p,p,precision)
        v = principal_root(z-t,p,p,precision)
        xmod = p**(precision-depth+1)
        x = ((m-v)//p**(depth-1))*u*pow(2*unit,-1,xmod) % xmod
        new_depth, remainder = divmod(2*depth-1,p)
        assert remainder == 0
        raw = (pow(x,-p,xmod)-1) % xmod
        wild = p**(p*new_depth)
        assert valuation(raw,p)==p*new_depth
        next_power = raw//wild
        phase = next_power % p
        principal = next_power*pow(phase,-p,modulus) % modulus
        assert principal % (p*p)==1
        unit = phase*principal_root(principal,p,p,digits-1) % (p**(digits-1))
        assert (pow(unit,p,modulus)-next_power)%modulus==0
        depth, digits = new_depth, digits-1
        modulus //= p
    assert depth == 3


if __name__ == "__main__":
    checked = 0
    for p,h,unit in product((7,11,13,17,37),(3,4,5),(1,-1,2,3,-4,8)):
        check_direct_local_unit(p,h,unit)
        checked += 1
    check_two_steps()
    check_local_chain()
    print(f"{checked} exact local expansions; both two-descent obstructions verified; "
          "the wild local chain of depths 39, 11, 3 lifts.")
