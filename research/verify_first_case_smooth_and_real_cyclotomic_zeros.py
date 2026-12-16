"""Exact checks for rational zero multiplicities and trace cross ratios."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd

from sympy import primitive_root


def fermat_quotient(value, prime):
    return (pow(value, prime - 1, prime**2) - 1) // prime


def finite_log_table(prime):
    inverses = [pow(i, -1, prime) for i in range(1, prime)]
    return [sum(pow(x, i, prime) * inverses[i - 1] for i in range(1, prime)) % prime
            for x in range(prime)]


def rational_checks(prime):
    finite_log = finite_log_table(prime)
    quotients = [None] + [fermat_quotient(i, prime) for i in range(1, prime)]
    distinct = {}
    pairs = 0
    for c in range(2, prime):
        for a in range(1, c):
            # Equal quotients suffice for both fractions to be Teichmuller.
            if not quotients[a] == quotients[c-a] == quotients[c]:
                continue
            x = a * pow(c, -1, prime) % prime
            assert finite_log[x] == 0
            assert distinct.setdefault(x, Fraction(a, c)) == Fraction(a, c)
            second_derivative = sum((i-1)*pow(x,i-2,prime) for i in range(2,prime)) % prime
            assert second_derivative == pow(x*(1-x), -1, prime)
            pairs += 1
    return pairs, len(distinct)


def split_chord_checks(q, prime):
    assert (prime-1) % q == 0
    modulus = prime**2
    root = pow(int(primitive_root(prime)), (prime-1)//q, prime)
    zeta = pow(root, prime, modulus)
    assert pow(zeta,q,modulus) == 1 and zeta != 1
    finite_log = finite_log_table(prime)
    trace = [(pow(zeta, i, modulus) + pow(zeta, -i, modulus)) % modulus
             for i in range((q+1)//2)]
    chord = [None]+[fermat_quotient(1-pow(zeta, i, modulus), prime) for i in range(1,q)]
    def diff_quot(i, j):
        return (chord[(i-j) % q]+chord[(-i-j) % q]) % prime
    checked = 0
    for a,b,c,d in combinations(range(len(trace)),4):
        den = (trace[a]-trace[c])*(trace[b]-trace[d]) % modulus
        z = (trace[a]-trace[b])*(trace[c]-trace[d])*pow(den,-1,modulus) % modulus
        assert gcd(z*(1-z), prime) == 1
        den_quot = diff_quot(a,c) + diff_quot(b,d)
        q_z = (diff_quot(a,b) + diff_quot(c,d) - den_quot) % prime
        q_comp = (diff_quot(a,d) + diff_quot(b,c) - den_quot) % prime
        assert q_z == fermat_quotient(z, prime) and q_comp == fermat_quotient(1-z, prime)
        assert finite_log[z % prime] == (-z*q_z - (1-z)*q_comp) % prime
        checked += 1
    return checked


def box_checks(q):
    # ceil(s*q/80) <= j < ceil((s+1/4)*q/80).
    intervals = [range((4*s*q + 319)//320, ((4*s+1)*q + 319)//320)
                 for s in (1,4,11,26)]
    signatures = set()
    for a,b,c,d in product(*intervals):
        if (a*a+b*b+c*c+d*d) % q == 0:
            continue
        pos = tuple(sorted((b-a,b+a,d-c,d+c)))
        neg = tuple(sorted((c-a,c+a,d-b,d+b)))
        assert len(set(pos+neg)) == 8 and min(pos+neg)>0 and max(pos+neg)<q//2
        assert (pos,neg) not in signatures
        signatures.add((pos,neg))
        # If an automorphism stabilizes the unit, it must carry pos[0]
        # to one of the four positive indices, modulo sign.
        for x in pos:
            v = x * pow(pos[0], -1, q) % q
            conjugated = sorted(min(j*v % q, (-j*v) % q) for j in pos)
            if conjugated == list(pos):
                assert v in (1, q-1)
    h = q//320
    assert len(signatures) >= h**3*max(0,h-2)
    return len(signatures)


if __name__ == "__main__":
    print("F_p rational pairs and distinct roots:",
          [(p,*rational_checks(p)) for p in (59,83,179,193,227,421,1093)])
    print("Two-digit trace/chord and finite-log identities:",
          [(q,p,split_chord_checks(q,p)) for q,p in ((7,29),(11,67),(13,53),(17,103),(23,47))])
    print("Distinct full-degree box signatures:",
          [(q,box_checks(q)) for q in (1009,2003,4001)])
