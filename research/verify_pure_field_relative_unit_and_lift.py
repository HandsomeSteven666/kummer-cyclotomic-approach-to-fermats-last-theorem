"""Finite checks of the group-ring identities, character pivots and tame local tests.

The finite modules used here do not assume the existence of a Fermat point.
"""
from itertools import product
from math import comb, gcd

from sympy import primerange


def multiply(poly, other, p):
    values = [0]*p
    for i, a in enumerate(poly):
        if a:
            for j, b in enumerate(other[:p-i]):
                values[i+j] = (values[i+j] + a*b) % p
    return values


def evaluate(coefficients, at, p):
    value = [0]*p
    for coefficient in reversed(coefficients):
        value = multiply(value, at, p)
        value[0] = (value[0] + coefficient) % p
    return value


def check_difference_operator(p):
    log = [0] + [(-1)**(i+1)*pow(i, -1, p) % p for i in range(1, p)]
    for a in range(1, p):
        substitution = [0]+[comb(a, i) % p for i in range(1, a+1)]
        assert evaluate(log, substitution, p) == [a*c % p for c in log]
    top = evaluate([0]*(p-1)+[1], log, p)
    norm = [sum(comb(j, i) for j in range(i, p)) % p for i in range(p)]
    assert top == norm
    factorial_inverse = 1
    exponential = [1]
    for i in range(1, p):
        factorial_inverse = factorial_inverse*pow(i, -1, p) % p
        exponential.append(factorial_inverse)
    assert evaluate(exponential, log, p) == [1, 1]+[0]*(p-2)


def pivot_patterns(p):
    evens = list(range(2, p-1, 2))
    count = 0
    for switches in product((False, True), repeat=len(evens)-1):
        nonzero = {2} | {n for n, bit in zip(evens[1:], switches) if bit}
        rows = [n if n in nonzero or p-1-n in nonzero else n+1 for n in evens]
        assert len(set(rows)) == (p-3)//2
        assert set(rows).isdisjoint(p-i for i in rows)
        assert set(rows) | {p-i for i in rows} == set(range(2, p-1))
        columns = [1]+[i for i in rows if i != 2]
        assert len(set(columns)) == (p-3)//2 and p-2 not in columns
        count += 1
    return count


def check_lift_correction(p):
    # A primitive unit direction and one p times a primitive direction.
    # The chosen first layer evaluates nontrivially on the latter divided by p.
    trials = 0
    for first_error, exceptional_error, tame_regular, tame_exceptional in product(
            range(p), range(1, p), range(p), range(p)):
        allowed = any((first_error + wild + tame*tame_regular) % p == 0 and
                      (exceptional_error + tame*tame_exceptional) % p == 0
                      for tame, wild in product(range(p), repeat=2))
        assert allowed == (tame_exceptional != 0)
        trials += 1
    return trials


def tame_symbols():
    count = 0
    split = nonsplit = 0
    for p in (5, 7, 11, 13, 17, 19):
        for ell in primerange(7, 2500):
            if (ell-1) % (3*p):
                continue
            rho = next(u for u in range(2, ell) if (u*u+u+1) % ell == 0)
            r = pow(rho, p, ell)
            exponent = (ell-1)//p
            three_symbol = pow(3, exponent, ell)
            if three_symbol == 1:
                split += 1
            else:
                nonsplit += 1
            for b in (1, 2, 3, 5):
                other = (r-r*r)*pow(b, p, ell) % ell
                assert pow(other, -2*exponent, ell) == pow(three_symbol, -1, ell)
                count += 1
            # Every base-field unit is a pth power after the unramified degree-p lift.
            assert ((ell**p-1)//p) % (ell-1) == 0
    assert split > 0 and nonsplit > 0
    return count, split, nonsplit


def arbitrary_prime_symbols():
    """Compare the two rational-prime tests with full residue-group power tests."""
    trials = detected_split = detected_inert = 0
    for p in (5, 7, 11, 13):
        for ell in primerange(5, 160):
            if ell == p:
                continue
            split = ell % 3 == 1
            size = ell if split else ell**2
            group_order = size - 1
            oriented_order = ell - 1 if split else ell + 1
            for rational_log in (0, 1):
                # In a cyclic residue group, these test both possible power statuses.
                rational_exponent = rational_log * (group_order // (ell-1))
                extend = rational_exponent % gcd(p, group_order) != 0
                degree = p if extend else 1
                embedding = (size**degree - 1) // group_order
                for oriented_log in range(oriented_order):
                    exponent = oriented_log * (group_order // oriented_order)
                    detected = exponent * embedding % gcd(p, size**degree - 1) != 0
                    sign = 1 if split else -1
                    predicted = (ell - sign) % (3*p) == 0 and oriented_log % p != 0
                    if split:
                        predicted = predicted and rational_log % p == 0
                    assert detected == predicted
                    detected_split += int(detected and split)
                    detected_inert += int(detected and not split)
                    trials += 1
    assert detected_split and detected_inert
    return trials, detected_split, detected_inert


if __name__ == "__main__":
    for prime in (5, 7, 11, 13, 17, 19, 23):
        check_difference_operator(prime)
    patterns = sum(pivot_patterns(p) for p in (5, 7, 11, 13, 17, 19, 23))
    lifts = sum(check_lift_correction(p) for p in (3, 5, 7))
    print("Group-ring tests at 7 primes; complete pivot patterns:", patterns)
    print("Wild and tame lift correction systems:", lifts)
    print("Oriented symbols, base-three trivial/nontrivial primes:", tame_symbols())
    print("General auxiliary-prime tests, detections above split/inert primes:",
          arbitrary_prime_symbols())

