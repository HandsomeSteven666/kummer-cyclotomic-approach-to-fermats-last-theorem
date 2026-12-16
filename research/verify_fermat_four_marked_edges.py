"""Small-exponent tests for one column, two columns, and four graph edges."""

import numpy as np
from flint import fmpz_poly
from sympy import primerange


def signatures(p):
    """Four linear probes and all integral-basis coordinates of lambda^4 K_1."""
    g = (p-1)//2
    t = fmpz_poly([0, 1])
    phi = fmpz_poly([1]*p)
    left, right = [], []
    for d in range(1, g+1):
        q = sum((t**(a*d % p) for a in range(pow(d, -1, p))), fmpz_poly()) % phi
        q2 = q*q % phi
        left.append((1+t**d)**2*q2 % phi)
        right.append(-4*t**d*q2 % phi)
    mod = p*p
    probes, coordinates = [], []
    for u in left:
        for v in right:
            value = u*v % phi
            probes.append([int(value(a)) % mod for a in (2, 3, 5, -2)])
            coordinates.append([int(value[j]) % mod for j in range(p-1)])
    return np.array(probes, dtype=np.int64), np.array(coordinates, dtype=np.int32)


def pack(values, mod):
    assert mod**4 <= 2**64
    result = (values[..., 0] % mod).astype(np.uint64)
    for j in range(1, 4):
        result = mod*result + (values[..., j] % mod).astype(np.uint64)
    return result


def verify(p):
    g, mod = (p-1)//2, p*p
    probes, full = signatures(p)
    count = len(probes)
    assert np.all(np.any(full != 0, axis=1))
    # A multiplicative Galois rotation puts the first positive row at 1.
    for a in range(g):
        assert np.count_nonzero(np.all(full[a] == full, axis=1)) == 1
    keys = pack(probes[:g, None, :] + probes[None, :, :], mod).ravel()
    order = np.argsort(keys)
    keys = keys[order]
    for i, key in enumerate(pack(probes, mod)):
        lo, hi = np.searchsorted(keys, key), np.searchsorted(keys, key, side="right")
        for candidate in order[lo:hi]:
            a, b = divmod(int(candidate), count)
            assert np.any((full[a] + full[b] - full[i]) % mod)
    for i in range(count):
        other = pack(probes[i] + probes[i:], mod)
        start, end = np.searchsorted(keys, other), np.searchsorted(keys, other, side="right")
        for offset in np.flatnonzero(end > start):
            j = i + int(offset)
            for candidate in order[start[offset]:end[offset]]:
                a, b = divmod(int(candidate), count)
                if (a == i and b == j) or (a == j and b == i):
                    continue
                if np.all((full[a] + full[b] - full[i] - full[j]) % mod == 0):
                    raise AssertionError((p, [(v//g+1, v%g+1) for v in (a, b, i, j)]))
    return count*(count+1)//2


def pairs(n):
    return n*(n-1)//2


def balanced_pairs(total, vertices):
    if not vertices:
        if total:
            raise ValueError("positive degree total on an empty vertex set")
        return 0
    degree, extra = divmod(total, vertices)
    return vertices*pairs(degree) + extra*degree


def boundary(p, primes):
    g = (p-1)//2
    s = (primes+1)*g
    target = g*(6*g-s)
    for singles in range(s+1):
        # Edges can be removed while keeping the singleton vertices.
        edges = max(0, target-2*singles)
        if balanced_pairs(2*edges, s) + pairs(singles) > pairs(s):
            continue
        outside = s-singles
        for cross in range(min(singles*outside, outside, edges)+1):
            internal = edges-cross
            if 2*internal+cross > outside*(s-1):
                continue
            star_paths = balanced_pairs(cross, singles)
            if balanced_pairs(2*internal, outside)+star_paths > pairs(outside):
                continue
            if balanced_pairs(2*internal+cross, outside)+star_paths+pairs(singles) > pairs(s):
                continue
            raise AssertionError((p, primes, singles, cross))


if __name__ == "__main__":
    primes = list(primerange(7, 257))
    tested_pairs = sum(verify(p) for p in primes)
    print(f"{len(primes)} primes, {primes[0]} through {primes[-1]}; "
          f"{tested_pairs} negative pairs, including repeated columns, checked.")
    for p, limit in ((13, 3), (71, 4), (73, 4)):
        boundary(p, limit)
    print("All three boundary incidence counts excluded.")
