"""Verify the leading-degree resultants and the two-centre interpolation kernel."""

from math import comb

from flint import fmpz, fmpz_poly, nmod_mat
from sympy import bernoulli, euler


def reciprocal_equations(limit):
    x = fmpz_poly([0, 1])
    c = x
    reduced = []
    for d in range(1, limit+1):
        if d > 1:
            c = x*(1+x)*c.derivative()
        reciprocal = fmpz_poly([c[d-j] for j in range(d+1)])
        poly = x**d*c-reciprocal
        for removed in (x+1, x*x+x+1):
            while poly % removed == 0:
                poly = poly//removed
        reduced.append(poly//poly.content())
    return x, reduced


def check_resultants(limit):
    x, polys = reciprocal_equations(limit)
    primes = set()
    largest = 0
    for i, upper in enumerate(polys):
        for lower in polys[:i+1]:
            value = abs(lower.resultant(upper(-1-x)))
            assert value != 0
            largest = max(largest, len(str(value)))
            reconstructed = fmpz(1)
            for q, e in value.factor():
                assert q.is_prime()
                reconstructed *= q**e
                primes.add(int(q))
            assert reconstructed == value
    wieferich = [q for q in sorted(primes) if q>3 and pow(2, q-1, q*q)==1]
    print("Maximum degree, pairs, distinct primes, longest resultant (digits):",
          limit, limit*(limit+1)//2, len(primes), largest)
    print("Maximum prime divisor:", max(primes))
    print("Possible base-2 Wieferich primes >3 among the divisors:", wieferich)
    assert not wieferich


def mod(rational, p):
    num, den = rational.as_numer_denom()
    return int(num)*pow(int(den), -1, p) % p


def jet_row(p, d, j, centre):
    return [0 if i<j else comb(i, j)*pow(centre, i-j, p) % p for i in range(d+1)]


def check_model(p, d, missing):
    assert 3 in missing and 4<=d<p-2
    rows = [jet_row(p,d,0,centre) for centre in (0,-1)]
    for j in range(1,d+1,2):
        if j not in missing:
            rows.extend(jet_row(p,d,j,centre) for centre in (0,-1))
    symmetric = [j for j in missing if j+1<=d]
    antisymmetric = [j for j in missing if j<=d]
    jets = nmod_mat(rows, p)
    dim = d+1-jets.rank()
    assert dim == len(symmetric)+len(antisymmetric)-1
    basis = []
    for j in symmetric:
        basis.append([0 if i==0 or i>j+1 else
                      mod(comb(j+1,i)*bernoulli(j+1-i,1),p) for i in range(d+1)])
    for j in antisymmetric:
        if j==3:
            continue
        multiplier = euler(j,1)/euler(3,1)
        row = []
        for i in range(d+1):
            high = comb(j,i)*euler(j-i,1) if i<=j else 0
            low = comb(3,i)*euler(3-i,1) if i<=3 else 0
            row.append(mod(high-multiplier*low,p))
        basis.append(row)
    mat = nmod_mat(basis,p)
    assert mat.rank()==dim and (jets*mat.transpose()).rank()==0
    assert max(i for i in range(d+1) if any(row[i] for row in basis))==min(d,max(antisymmetric)+1)


if __name__=="__main__":
    check_resultants(8)
    samples=0
    for p in (17,23,37,59):
        for d in range(4,14):
            for missing in ({3},{3,5},{3,7,9},{3,5,7,9,11,13}):
                check_model(p,d,missing)
                samples+=1
    print("Two-centre systems verified, including all explicit basis vectors:",samples)
