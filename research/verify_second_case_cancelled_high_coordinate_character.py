"""Exact local and finite-field checks for X^2 V/(E_* W) on the true axes."""

from itertools import combinations
from math import prod

from flint import nmod_mat
from sympy import divisors, isprime, primerange, primitive_root

from verify_second_case_central_root_height_from_marked_high_primes import (
    principal_root, root_labels,
)


def norm_target(p, modulus, arg=1):
    ell = pow(p, p - 1, modulus)
    return (2 * pow(ell, p, modulus) - pow(ell + 2 * arg, p, modulus)) % modulus


def tangent(p, modulus):
    c = (p - 1) * (2 * p - 1) // 6
    g = (1 - 3 * p) * (1 - 4 * p) * pow(20, -1, modulus)
    derivative = -2 * p * pow(pow(p, p-1, modulus) + 2, p-1, modulus)
    return (p*c*derivative + norm_target(p, modulus) *
            ((2 - (p-1)*pow(2, -1, modulus))*c + p-1 - g)) % modulus


def local_jets():
    count = 0
    for p, q in ((7, 29), (11, 23), (13, 53), (17, 103), (37, 149)):
        c0 = (p-1)*(2*p-1)//6
        for w in (1, 2, 3):
            depth = 9*w + 2
            modulus, target_modulus = q**depth, q**(4*w)
            for lead in (1, 2):
                ramp = lead*q**w
                alpha = lead + 1
                z = principal_root((1 + pow(ramp, p, modulus)) % modulus, p, q, depth)
                u = principal_root(sum(pow(z, i, modulus) for i in range(p)) *
                                   pow(p, -1, modulus) % modulus, p, q, depth)
                m = alpha*principal_root(1+ramp, p, q, depth)
                v = -alpha*principal_root((z-ramp) % modulus, p, q, depth)
                h0 = (m-v)*pow(2, -1, modulus) % modulus
                for rho in root_labels(p, q, depth):
                    big_r = rho*alpha**(p-1)*u % modulus
                    # c=a*ramp, n=-c/R, reduced only after dividing q^w.
                    small_n = -alpha**p*ramp*pow(big_r, -1, modulus) % modulus
                    raw = -p*(m+v) % modulus
                    assert raw % q**w == small_n % q**w == 0
                    x = (raw//q**w)*pow(2*(small_n//q**w), -1, modulus//q**w)
                    zeta = pow(x, p, modulus//q**w)
                    assert (zeta-1) % q**(2*w) == 0
                    gden = ((zeta-1)//q**(2*w))*p*pow(c0*lead**2, -1, target_modulus)
                    value = (norm_target(p, target_modulus, zeta)*x*x*alpha**(2*p) *
                             pow(big_r**2*h0**2*gden, -1, target_modulus)) % target_modulus
                    expect = (norm_target(p, target_modulus) + tangent(p, target_modulus) *
                              ramp**2*pow(p*p, -1, target_modulus)) % target_modulus
                    assert value == expect
                    count += 1
    print("A and B local jets:", count)


def split_axis():
    count = 0
    for p, q in ((7, 29), (11, 23), (13, 53), (17, 103), (37, 149)):
        c0 = (p-1)*(2*p-1)//6
        for eps in root_labels(p, q, 1)[1:]:
            for kappa in (1, 2):
                for a_scale, b_scale, m, h in ((3, 2, 4, 3), (5, 1, 2, 6)):
                    v = -eps*m
                    x = kappa*pow(2, -1, q)*pow(p, 1-h, q)*(m+v)*pow(a_scale*b_scale, -1, q) % q
                    epart = x*pow(pow(p, 2*h-2, q)*a_scale**2, -1, q) % q
                    wpart = pow(x, p-1, q)*pow(p*b_scale**2, -1, q) % q
                    hminus = kappa*(m-v)*pow(2, -1, q)
                    vpart = -pow(2*pow(kappa, -1, q), p, q)*pow(x, p*p, q)*pow(hminus**2, -1, q)
                    quotient = c0*x*x*vpart*pow(epart*wpart, -1, q) % q
                    expected = p*c0*((1-eps)*pow(1+eps, -1, q))**2
                    assert pow(quotient, (q-1)//p, q) == pow(expected, (q-1)//p, q)
                    count += 1
    print("D local classes:", count)


def wild_digits():
    count = 0
    for p in (7, 11, 13, 17, 19, 23, 29, 37):
        c0 = (p-1)*(2*p-1)//6
        assert (15*tangent(p,p) - 19) % p == 0
        for h in (3, 4, 6):
            depth = 10*h
            modulus = p**depth
            for digit in (1, 2, p-1):
                u = digit*p**h
                z = principal_root(1 + pow(u,p,modulus), p, p, depth-1)
                avg_num = sum(pow(z,i,modulus) for i in range(p))
                assert avg_num % p == 0
                avg = principal_root(avg_num//p, p, p, depth-4)
                m = principal_root(1+u,p,p,depth-4)
                minus_v = principal_root(z-u,p,p,depth-4)
                assert (m-minus_v) % p**(h-1) == 0
                md = p**(depth-h-6)
                x = (m-minus_v)//p**(h-1)*avg*pow(2*digit,-1,md) % md
                s = (u//p)**2
                target = p**(2*h)
                xp = pow(x,p,md)
                assert (xp-1) % p**(2*h-1) == 0
                g = (xp-1)//p**(2*h-1)*pow(c0*digit**2,-1,target)
                side = (m+minus_v)*pow(2,-1,target)
                value = norm_target(p,target,xp)*x*x*pow(avg**2*side**2*g,-1,target)
                assert (value-norm_target(p,target)-s*tangent(p,target)) % target == 0
                count += 1
    assert tangent(19,19**3) == 4826
    print("wild local digits:",count)


def cofactor_character():
    count = 0
    for p, q in ((7, 29), (11, 23), (13, 53), (17, 103), (37, 149)):
        for x in root_labels(p, q, 1)[1:]:
            for kappa in (1, 2):
                for h, a, b0, d, jc in ((3, 2, 5, 3, 1), (4, 3, 2, 5, 2)):
                    b = pow(b0, p, q)
                    n = pow(p, h, q)*a*b*d % q
                    m_plus_v = -2*n*x*pow(p, -1, q) % q
                    actual = kappa*d*(x-1)*pow(pow(p, 2*h-2, q)*a**2*jc, -1, q)
                    formula = 4*kappa*d**3*x*x*(x-1)*pow(jc*m_plus_v**2, -1, q)
                    assert (actual - b*b*formula) % q == 0
                    assert pow(formula, (q-1)//p, q) == pow(actual, (q-1)//p, q)
                    count += 1
    print("true cofactor character identities:", count)


def forced_blocks(p):
    primes = sorted(set(primerange(2, 102)) | {d+1 for d in divisors(p-1) if isprime(d+1)})
    assert [s for s in primes if s != p and pow(s,p-1,p*p) == 1] == [2]
    rows_per = len(primes)+1
    rows, blocks, usable = [], [], 0
    for k in range(2, 4*p+1, 2):
        q = k*p+1
        if k % p == 0 or not isprime(q):
            continue
        gen = int(primitive_root(q))
        step = pow(gen, p, q)
        group, elem = set(), 1
        for _ in range(k):
            group.add(elem)
            elem = elem*step % q
        if any((-1-a) % q in group for a in group):
            continue
        k0 = norm_target(p, q)
        if not k0:
            continue
        usable += 1
        unity = pow(gen, k, q)
        logs, elem = {}, 1
        for i in range(p):
            logs[elem] = i
            elem = elem*unity % q
        rows.append([logs[pow(r, k, q)] for r in primes+[k0]])
        if len(rows) >= rows_per and nmod_mat(rows, p).rank() == rows_per:
            blocks.append(q)
            rows.clear()
    assert (len(primes), len(blocks)) == {1093:(29,3), 3511:(30,10)}[p]
    print("p, columns in support, usable rows, disjoint full-rank blocks, endpoints:",
          p, len(primes), usable, len(blocks), blocks)


def large_exponent():
    p = 10000000000001293
    q = 4*p + 1
    factors = [2, 5, 31, 47, 229, 2497604797, 4000000000000517]
    assert all(isprime(r) and r < 2**64 for r in [p,q]+factors)
    assert prod(factors) == (p-1)*(2*p-1)//6
    gen = int(primitive_root(q))
    group = {pow(gen, p*i, q) for i in range(4)}
    assert len(group) == 4 and all((-1-a)%q not in group for a in group)
    k0 = norm_target(p, q)
    for i in range(len(factors)+1):
        for chosen in combinations(factors,i):
            assert pow(prod(chosen), 4, q) != pow(k0, 4, q)
    assert tangent(p,q) != 0
    print("large exponent; q, K0, K0^4, tangent:", q, k0, pow(k0,4,q), tangent(p,q))


if __name__ == "__main__":
    local_jets()
    split_axis()
    wild_digits()
    cofactor_character()
    forced_blocks(1093)
    forced_blocks(3511)
    large_exponent()
