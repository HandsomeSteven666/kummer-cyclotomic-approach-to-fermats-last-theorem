"""Exact finite-field counts and period traces used in the CM-period criterion."""

from math import gcd
from sympy import isprime, primitive_root


def cosets(p, f):
    g = int(primitive_root(p))
    return g, [[pow(g, j + f * k, p) for k in range((p - 1) // f)]
               for j in range(f)]


def orientation_scan(p, f, ell):
    assert isprime(p) and isprime(ell) and (ell - 1) % p == 0
    assert (ell - 1) % (p * p) and (p - 1) % (2 * f) == f
    g, rows = cosets(p, f)
    k = (ell - 1) // p
    root = pow(int(primitive_root(ell)), k, ell)
    logs = {pow(root, j, ell): j for j in range(p)}
    slopes = sorted(pow(g, a * ((p - 1) // f), p) for a in range(f)
                    if gcd(a, f) == 1)
    atoms = [[pow(root, a, ell) for a in row] for row in rows]
    admissible = [set() for _ in slopes]
    assert len(slopes) == 2
    powers = {}
    for ratio in range(1, ell):
        powered = pow(ratio, p, ell)
        powers.setdefault(powered, []).append(ratio)
        if powered == ell - 1:
            continue
        row_logs = []
        for row in atoms:
            value = 1
            for atom in row:
                value = value * (1 + ratio * atom) % ell
            row_logs.append(logs[pow(value, k, ell)])
        symbols = [(row_logs[j] - row_logs[(j + f // 2) % f]) % p
                   for j in range(f)]
        for slope, allowed in zip(slopes, admissible):
            if all(symbols[(j + 1) % f] == slope * symbols[j] % p
                   for j in range(f)):
                allowed.add(ratio)
    total = sum(len(values) * len(powers.get((-1 - powered) % ell, []))
                for powered, values in powers.items())
    union = admissible[0] | admissible[1]
    def count(allowed):
        return sum(1 for x in allowed for y in allowed
                   if (1 + pow(x, p, ell) + pow(y, p, ell)) % ell == 0
                   and y * pow(x, -1, ell) % ell in allowed)
    return slopes, tuple(map(len, admissible)), total, count(union), tuple(map(count, admissible))


def exact_period_coefficients(p, f):
    """Use the integer group ring of the additive group of order p."""
    _, rows = cosets(p, f)
    def numerator(reverse):
        coeff = [1] + [0] * (p - 1)
        for j, row in enumerate(rows):
            multiplicity = 1 + (j == reverse) - (j == (reverse + f // 2) % f)
            for _ in range(multiplicity):
                for a in row:
                    coeff = [2 * x - coeff[(i - a) % p]
                             for i, x in enumerate(coeff)]
        assert sum(coeff) == 1
        return coeff
    positive, negative = numerator(0), numerator(f // 2)
    assert all(positive[j] == negative[-j % p] for j in range(p))
    b = [positive[row[0]] - negative[row[0]] for row in rows]
    assert all(all(positive[i] - negative[i] == value for i in row)
               for row, value in zip(rows, b))
    s = (p - 1) // f
    assert (p * positive[0] - 1) % s == 0
    mersenne = 2**p - 1
    trace = 2 * (f * mersenne - (p * positive[0] - 1) // s)
    assert 0 < trace <= 4 * f * mersenne
    return b[:f // 2], trace


def spectral_scan(p, f, ell, capacity):
    """Project the auxiliary symbols onto all primitive character roots."""
    assert isprime(p) and isprime(ell) and (ell - 1) % p == 0
    assert (p-1) % (2*f) == f and (ell-1) % (p*p)
    g, rows = cosets(p, f)
    k = (ell-1)//p
    root = pow(int(primitive_root(ell)), k, ell)
    logs = {pow(root, j, ell): j for j in range(p)}
    atoms = [[pow(root, a, ell) for a in row] for row in rows]
    slopes = [pow(g, a*((p-1)//f), p) for a in range(f) if gcd(a,f)==1]
    if f == p - 1:
        slopes.remove(g)
    modes = [[pow(slope,-j,p) for j in range(f)] for slope in slopes]
    powers = {}
    spectra = {}
    for t in range(1, ell):
        z = pow(t, p, ell)
        powers.setdefault(z, []).append(t)
        if z == ell-1:
            continue
        chars = []
        for row in atoms:
            w = 1
            for a in row:
                w = w*(1+t*a) % ell
            chars.append(logs[pow(w, k, ell)])
        # Subtract conjugates; this doubles each primitive odd coefficient.
        marks = [w - chars[(j+f//2)%f] for j,w in enumerate(chars)]
        spectra[t] = sum(1<<i for i,mode in enumerate(modes)
                         if sum(a*b for a,b in zip(mode,marks)) % p)
    total = independent = common = 0
    for x, mx in spectra.items():
        ys = powers.get((-1-pow(x,p,ell)) % ell, [])
        total += len(ys)
        if mx.bit_count() > capacity:
            continue
        inv = pow(x,-1,ell)
        for y in ys:
            my, mz = spectra[y], spectra[y*inv % ell]
            independent += max(my.bit_count(), mz.bit_count()) <= capacity
            common += (mx | my | mz).bit_count() <= capacity
    return total, independent, common


if __name__ == '__main__':
    examples = [
        (13, 4, 79, ([5, 8], (9, 7), 338, 14, (2, 0))),
        (37, 4, 223, ([6, 31], (3, 11), 2738, 12, (0, 0))),
        (61, 4, 367, ([11, 50], (5, 13), 7442, 0, (0, 0))),
        (19, 6, 229, ([8, 12], (3, 1), 722, 0, (0, 0))),
        (31, 6, 373, ([6, 26], (1, 1), 1922, 0, (0, 0))),
    ]
    for p, f, ell, expected in examples:
        result = orientation_scan(p, f, ell)
        assert result == expected
        print(p, f, ell, result)
    for p, f, ell, counts in [(13,4,2341,(3380,6,(0,6))),
                              (19,6,1597,(722,2,(2,0))),
                              (19,6,3079,(2888,2,(0,2)))]:
        result = orientation_scan(p, f, ell)
        assert result[2:] == counts
        print(p, f, ell, result)
    for p, f in [(13, 4), (19, 6), (37, 4), (61, 4), (79, 6)]:
        b, trace = exact_period_coefficients(p, f)
        print(p, 'coefficients mod p', [x % p for x in b],
              'positive trace mod p^4', trace % p**4)
        if p == 61:
            assert trace % p**4 == 11077417 and trace % p**2 == 0 and trace % p**3
    for p, f, ell, capacity, expected in [
        (37, 4, 223, 1, (2738, 12, 0)),
        (233, 8, 1399, 2, (108578, 0, 0)),
    ]:
        result = spectral_scan(p, f, ell, capacity)
        assert result == expected
        print(p, 'primitive Fourier support counts at', ell, result)
