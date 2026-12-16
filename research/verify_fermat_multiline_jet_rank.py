"""Exact five-derivative Fourier rank certificates for 7 <= p < 10000."""

from flint import fmpz_mod_poly_ctx, nmod_mat
from sympy import isprime, primerange, primitive_root


def powers(base, size, modulus):
    result = [1]
    for _ in range(1, size):
        result.append(result[-1]*base % modulus)
    return result


def determinant3(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def bad_weights(p, q, unresolved):
    g = (p-1)//2
    generator = int(primitive_root(q))
    zetas = powers(pow(generator, (q-1)//p, q), p, q)
    phases = powers(pow(generator, (q-1)//g, q), g, q)
    representatives = powers(int(primitive_root(p)), g, p)
    units = [0]+[(1+z)*pow(1-z, -1, q) % q for z in zetas[1:]]
    a = (p*p-1)*pow(3, -1, q) % q
    b = (3*p**4-5*p*p+2)*pow(15, -1, q) % q
    jet = [[] for _ in range(6)]
    for u in units:
        u2 = u*u % q
        values = (1, -u, a+u2, -u*(2*a+u2), b+u2*(3*a+u2))
        for n, value in enumerate(values, 1):
            jet[n].append((1-u2)*value % q)
    ring = fmpz_mod_poly_ctx(q)
    chirp = ring([phases[(m*(m-1)//2) % g] for m in range(2*g-1)])
    unchirp = [phases[(-m*(m-1)//2) % g] for m in range(g)]

    def transform(entries):
        reversed_input = [(entries[j]*unchirp[j]) % q for j in reversed(range(g))]
        convolution = (ring(reversed_input)*chirp).coeffs()
        convolution.extend([0]*(2*g-1-len(convolution)))
        return [int(convolution[g-1+m])*unchirp[m] % q for m in range(g)]

    blocks = {}
    for n in range(1, 6):
        row = [pow(units[t], n+1, q) for t in representatives]
        for h in range(1, 4 if n % 2 else 3):
            samples = [v*jet[n][h*t % p] % q for t, v in zip(representatives, row)]
            blocks[n, h] = transform(samples)
    remaining = set()
    for m, parity in unresolved:
        if parity == 1:
            minor = determinant3([[blocks[n, h][m] for h in (1, 2, 3)] for n in (1, 3, 5)])
        else:
            minor = blocks[2, 1][m]*blocks[4, 2][m]-blocks[2, 2][m]*blocks[4, 1][m]
        if minor % q == 0:
            remaining.add((m, parity))
    return remaining


def certify(p):
    step = p*(p-1)
    q = 1
    unresolved = {(m, parity) for m in range((p-1)//2) for parity in (0, 1)}
    for attempt in range(1, 9):
        q += step
        while not isprime(q):
            q += step
        unresolved = bad_weights(p, q, unresolved)
        if not unresolved:
            return attempt
    raise AssertionError((p, sorted(unresolved)))


def three_rows(p):
    """Direct rank in the real embeddings for rows 1, 2, 3, without a Fourier transform."""
    g = (p-1)//2
    q = 1
    for attempt in range(1, 9):
        q += 2*p
        while not isprime(q):
            q += 2*p
        zetas = powers(pow(int(primitive_root(q)), (q-1)//p, q), p, q)
        units = [0]+[(1+z)*pow(1-z, -1, q) % q for z in zetas[1:]]
        a = (p*p-1)*pow(3, -1, q) % q
        d = (3*p**4-5*p*p+2)*pow(15, -1, q) % q
        jets = [[] for _ in range(6)]
        for v in units:
            v2 = v*v % q
            for n, value in enumerate((1, -v, a+v2, -v*(2*a+v2), d+v2*(3*a+v2)), 1):
                jets[n].append((1-v2)*value % q)
        for orders in ((1, 3, 5), (2, 4)):
            rows = []
            for n in orders:
                for s in range(1, g+1):
                    block = [jets[n][s*b % p] for b in range(1, g+1)]
                    row = []
                    for r in (1, 2, 3):
                        value = pow(units[s*r % p], n+1, q)
                        row.extend(value*entry % q for entry in block)
                    rows.append(row)
            if nmod_mat(rows, q).rank() != len(rows):
                break
        else:
            return attempt
    raise AssertionError(f"three-row rank not certified at {p}")


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--three-rows"]:
        primes = list(primerange(7, 1000))
        attempts = [three_rows(p) for p in primes]
        print(f"Three fixed rows: full rational rank on {len(primes)} primes; "
              f"at most {max(attempts)} auxiliary primes per exponent.")
        sys.exit(0)
    primes = list(primerange(7, 10000))
    attempts = [certify(p) for p in primes]
    print(f"{len(primes)} primes, {sum(p-1 for p in primes)} Fourier minors certified; "
          f"at most {max(attempts)} auxiliary primes per exponent.")
