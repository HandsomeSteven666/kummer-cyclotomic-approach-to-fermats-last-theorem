"""Count both Fermat side-root tests at auxiliary primes 6p+1."""

from fractions import Fraction
from math import isqrt

import numpy as np
from flint import fmpq, fmpz
from sympy import primerange

from verify_paired_side_power_auxiliaries import (
    add, affine_forms, candidate_rows, factor, half_table, neg,
    prime_labels, primitive_root, residue_masks, evaluate,
)


def character_rows():
    primes = prime_labels()
    rows = candidate_rows()
    for s in [(1, 2), (-1, -2)]:
        rows.append((s, None, factor(neg(s), primes), factor(add(s, (-2, 0)), primes)))
    # For the final row, its first form is used on the quadratic part,
    # its second on the cubic part. These detect q modulo 7.
    rows.append((None, None, factor((-7, 0), primes), factor((-7, -21), primes)))
    return rows


def class_histograms(rows, order, offset):
    labels, matrix, offsets = affine_forms(rows, order)
    left = half_table(matrix[:len(labels)//2], order)
    right = half_table(matrix[len(labels)//2:], order)
    bits = 1 << np.arange(len(rows)-1, dtype=np.int64)
    counts = np.zeros((order, 1 << len(bits)), dtype=np.int64)
    for values in left:
        phases = (right + values + offset*offsets) % order
        aa, bb = phases[:, :-2:2], phases[:, 1:-2:2]
        if order == 2:
            admissible = (aa == 0) & (bb == 0)
            residue = phases[:, -2]
        else:
            admissible = (aa != 0) & (bb != 0) & (aa != bb)
            residue = phases[:, -1]
        words = admissible @ bits
        combined = words + (residue.astype(np.int64) << len(bits))
        counts += np.bincount(combined, minlength=counts.size).reshape(counts.shape)
    assert int(counts.sum()) == order**len(labels) and len(labels) == 13
    return counts


def disjoint_count(quadratic, cubic, mask):
    # Each requested block of columns is contiguous (15, 2, or all 17).
    shift = (mask & -mask).bit_length()-1
    size = 1 << mask.bit_count()
    assert mask >> shift == size-1
    positions = np.arange(len(quadratic))
    projected = (positions & mask) >> shift
    q = np.zeros(size, dtype=np.int64)
    c = np.zeros(size, dtype=np.int64)
    np.add.at(q, projected, quadratic)
    np.add.at(c, projected, cubic)
    for i in range(mask.bit_count()):
        blocks = c.reshape(-1, 2, 1 << i)
        blocks[:, 1, :] += blocks[:, 0, :]
    return int(q @ c[::-1])


def census(rows):
    qhist = class_histograms(rows, 2, 1)
    by_class = {}
    second_mask = (1 << 15)-1
    first_mask = 3 << 15
    for congruence, offset in [(7, 2), (31, 1)]:
        chist = class_histograms(rows, 3, offset)
        for j in range(6):
            r = pow(3, j, 7)
            q = qhist[j%2]
            c = chist[-j%3]
            total = int(q.sum())*int(c.sum())
            first = disjoint_count(q, c, first_mask)
            second = disjoint_count(q, c, second_mask)
            both = disjoint_count(q, c, second_mask | first_mask)
            assert total == 6**12 and Fraction(first,total) == Fraction(8,9)
            by_class[congruence, r] = (total, first, second, both)
            print(congruence, r, total, first, second, both, Fraction(both,total))
        totals = tuple(sum(by_class[congruence,r][i] for r in range(1,7)) for i in range(4))
        assert Fraction(totals[2], totals[0]) == Fraction(14275, 31104)
        assert Fraction(totals[3], totals[0]) == Fraction(114275, 279936)
        without_one = tuple(t-u for t,u in zip(totals,by_class[congruence,1]))
        print("q != 1 mod 7:", congruence, *without_one, Fraction(without_one[3],without_one[0]))
    return by_class


def verify_residues(rows):
    # Check the Frobenius class coordinates and the extra two masks using
    # direct field arithmetic, even when (q-1)/6 is composite.
    count = 0
    for q in primerange(67, 30000):
        if q%36 not in (7,31):
            continue
        n = (q-1)//6
        w = pow(int(primitive_root(q)), (q-1)//3, q)
        j = next(i for i in range(6) if pow(3,i,7) == q%7)
        assert pow(-7,(q-1)//2,q) == (-1)**(j%2) % q
        assert pow(evaluate((-7,-21),w,q),(q-1)//3,q) == pow(w,-j,q)
        a,b = residue_masks(rows[:-1],n,q)
        for i,s in enumerate((1+2*w,-1-2*w)):
            passed = (pow(s,n,q)+pow(2-s,n,q)-1) % q == 0
            assert bool(a & b & (1 << (15+i))) == passed
        count += 1
    print("direct rational primes verified:", count)


def verify_granville_congruences():
    count = 0
    for q in primerange(67, 100000):
        if q%36 not in (7,31) or q%7 == 1:
            continue
        pairs = []
        for absolute_b in range(1, 1+isqrt(4*q//27)):
            square = 4*q-27*absolute_b**2
            a = isqrt(square)
            if a*a != square:
                continue
            a = a if a%3 == 1 else -a
            for b in (absolute_b, -absolute_b):
                if (b%4 == 1 if a%2 else (b-q-3)%8 == 0):
                    pairs.append((a,b))
        assert len(pairs) == 1
        a,b = pairs[0]
        c = ((q-1)//3) % 3
        congruence = ((b%3 == 1 and (a+b+c)%7 == 0) or
                      (b%3 == 2 and (a+b+2*c)%7 == 0))
        n = (q-1)//6
        w = pow(int(primitive_root(q)), 2*n, q)
        template = any((pow(s,n,q)+pow(2-s,n,q)-1) % q == 0
                       for s in (1+2*w,-1-2*w))
        assert template == congruence
        count += 1
    assert count == 1342
    print("Granville rational congruences verified:", count)


def verify_large_examples():
    for k,p in [(94,4217126617741589575995641), (122,1545314586433142560447)]:
        q = 6*p+1
        assert fmpz(p).is_prime() and fmpz(q).is_prime() and fmpq.bernoulli(k).numerator%p == 0
        s = pow(q-3, (q+1)//4, q)
        assert s*s % q == q-3
        residues = [(pow(t,p,q)+pow(2-t,p,q)-1) % q for t in (s,-s)]
        assert all(residues)
        w = (s-1)*pow(2,-1,q) % q
        roots = {x%q for x in (1,-1,w,-w,w*w,-w*w)}
        assert len(roots) == 6 and all(pow(x,6,q) == 1 for x in roots)
        assert all(sum(pow(x,p,q) for x in (6-i+j,6+i-j,-6-i-j)) % q
                   for i in roots for j in roots)
        print("large irregular pair", p, k, q, residues)


if __name__ == "__main__":
    rows = character_rows()
    verify_granville_congruences()
    verify_large_examples()
    verify_residues(rows)
    census(rows)
