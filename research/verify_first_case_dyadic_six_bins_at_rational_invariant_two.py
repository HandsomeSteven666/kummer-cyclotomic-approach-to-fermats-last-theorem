"""Dyadic six-bin obstructions and prime-power conductor certificates."""

from argparse import ArgumentParser
from math import gcd, lcm
from random import Random
from subprocess import run

from flint import fmpz_poly, nmod_poly
from sympy import factorint, n_order, primitive_root


def general_cutoff(q, Q):
    x = fmpz_poly([0, 1])
    phi = fmpz_poly.cyclotomic(q-1)
    k = phi.degree()
    vectors = []
    for j in range(q-1+k):
        polynomial = x**j % phi
        vectors.append([int(polynomial[i]) for i in range(k)])
    B = max(sum(map(abs, v)) for v in vectors[:q-1])
    trial = [1]*k
    rng = Random(q)
    for attempt in range(100):
        if all(sum(s*t for s, t in zip(v, trial)) for v in vectors[:q-1]):
            break
        trial = [rng.randint(1, q) for i in range(k)]
    else:
        trial = [(2*B+1)**i for i in range(k)]
    assert all(sum(s*t for s, t in zip(v, trial)) for v in vectors[:q-1])
    H = max(abs(sum(a*b for a, b in zip(v, trial))) for v in vectors[:q-1])
    D = 1+sum(max(sum(map(abs, v)) for v in vectors[j:j+k]) for j in range(k))
    return Q*(4*B*H*3*Q*D)**k


def prime_tower(q):
    tame = q-1
    while tame%2 == 0:
        tame //= 2
    modulus = lcm(tame, 3, q)
    degree = int(n_order(2, modulus))
    val = 1
    while pow(2, degree, q**(val+1)) == 1:
        val += 1
    Q = q**val
    g = int(primitive_root(q*q))
    assert pow(2, degree, modulus) == 1
    assert n_order(g, q*q) == q*(q-1)
    bound = general_cutoff(q, Q)
    x = nmod_poly([0, 1], 2)
    n, a = q, 1
    worst = 0
    while n <= bound:
        stride = q**max(0, a-1-val)
        length = (q-1)*(n//q)//stride
        root_order = tame*(n//q)//stride
        remaining = x**root_order+1
        if a > 1:
            remaining //= x**(root_order//q)+1
        step = pow(g, stride, n)
        factor = 1
        initial = None
        for offset in range(min(stride, 128)):
            bins = [[0]*root_order for _ in range(6)]
            residue = factor
            for j in range(length):
                bins[residue%6][j%root_order] ^= 1
                residue = residue*step % n
            assert residue == factor
            polys = [nmod_poly(row, 2) for row in bins]
            if a == 1:
                initial = remaining
                for i in range(3):
                    initial = initial.gcd(polys[i]+polys[i+3])
            for p in polys:
                remaining = remaining.gcd(p)
            if remaining.degree() == 0:
                break
            factor = factor*g % n
        if remaining.degree() != 0:
            return (q, a, remaining.degree(), initial)
        if a == 1:
            assert initial == (x+1 if q%12 == 7 else nmod_poly([1], 2))
        worst = max(worst, offset+1)
        n *= q
        a += 1
    return (q, a-1, worst, Q, degree)


def check_doubling():
    for n in range(5, 115, 2):
        if n%3 == 0:
            continue
        units = [u for u in range(1, n) if gcd(u, n) == 1]
        for b in units:
            b2, carry = (2*b)%n, (2*b)//n
            for s in units:
                u = s*pow(2, -1, n)%n
                assert b2*u%n == b*s%n and 2*u == s+(s%2)*n
            assert set(carry+2*k for k in (-1, 0)) <= {-2, -1, 0, 1}
        assert len([r for r in units if r%2]) == len(units)//2


def verify_interval_identity():
    """Verify the paired identity before character evaluation in F2[U/{±1}]."""
    for n in range(5, 510, 2):
        if n%3 == 0:
            continue
        units = [s for s in range(1, n) if gcd(s, n) == 1]
        half = [s for s in units if 2*s < n]
        summands = {s for s in half if s%3 != -n%3}
        interval = [s for s in half if 3*s < n]
        triple = lambda s: min((3*s)%n, (-3*s)%n)
        assert summands == set(half) ^ {triple(s) for s in half} ^ {triple(s) for s in interval}
        augmentation = any(sum(s%6 == i for s in units)%2 for i in range(6))
        primes = tuple(factorint(n))
        assert augmentation == (len(primes) == 1 and primes[0]%12 != 1)


def interval_obstructions():
    x = nmod_poly([0, 1], 2)
    for n, expected in ((29, x**3+x+1), (41, sum(x**i for i in range(5))),
                        (67, x*x+x+1), (121, sum(x**i for i in range(11)))):
        g = int(primitive_root(n))
        h = int(n_order(g, n))
        odd = h
        while odd%2 == 0:
            odd //= 2
        bins = [[0]*odd for _ in range(6)]
        interval = [0]*odd
        s = 1
        for i in range(h):
            bins[s%6][i%odd] ^= 1
            if 3*s < n:
                interval[i%odd] ^= 1
            s = s*g % n
        allowed = (x**odd+1)//(x+1)
        common = allowed
        for b in bins:
            common = common.gcd(nmod_poly(b, 2))
        assert common == nmod_poly(interval, 2).gcd(allowed) == expected


def relative_class_numbers():
    x = fmpz_poly([0, 1])
    delta = (0, 1, -1)
    for n, expected in ((5, 1), (7, 1), (11, 1), (13, 1), (17, 1),
                        (19, 9), (23, 23), (29, 8), (31, 755), (41, 16),
                        (67, 296018092964), (121, 1903982989527556983970816)):
        g = int(primitive_root(n))
        h = int(n_order(g, n))
        odd = h
        while odd%2 == 0:
            odd //= 2
        index = {pow(g, i, n): i%odd for i in range(h)}
        interval, numerator = [0]*odd, [0]*odd
        for v in range(1, 3*n+1):
            if v%n in index:
                j = index[v%n]
                if 3*v < n:
                    interval[j] += 1
                numerator[j] += v*delta[v%3]
        modulus = sum(x**i for i in range(odd))
        polynomial = fmpz_poly(interval)
        twist = delta[n%3]*x**index[3]
        assert (fmpz_poly(numerator)+6*n*twist*polynomial)%modulus == 0
        # The product of chi(3) over the nonprincipal odd-order characters is 1.
        assert modulus.resultant(polynomial) == expected


def certify_41_with_gp(executable):
    code = (
        'P=polsubcyclo(41,5);if(type(P)=="t_VEC",P=P[1]);\n'
        'D=polredabs(polcompositum(P,x^2+x+1)[1]);\n'
        'b=bnfinit(P,1);print([b.disc,b.cyc,bnfcertify(b)])\n'
        'b=bnfinit(D,1);print([b.disc,b.cyc,bnfcertify(b)])\nquit\n'
    )
    result = run([executable, "-q", "-f", "-s", "120M"], input=code,
                 text=True, capture_output=True, check=True)
    assert not result.stderr.strip(), result.stderr
    assert result.stdout.splitlines() == [
        "[2825761, [], 1]", "[-1940336830676403, [2, 2, 2, 2], 1]"]
    print(result.stdout, end="", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--gp", help="also certify the two ideal class groups for n=41")
    args = parser.parse_args()
    check_doubling()
    verify_interval_identity()
    interval_obstructions()
    relative_class_numbers()
    if args.gp:
        certify_41_with_gp(args.gp)
    certificates = {5: 7, 7: 8, 17: 22, 19: 24, 23: 50, 31: 35, 43: 57,
                    47: 111, 53: 116, 59: 142, 71: 115, 79: 111, 83: 203,
                    89: 181, 101: 158, 107: 272, 127: 155, 139: 214,
                    173: 411, 199: 261}
    for q, levels in certificates.items():
        data = prime_tower(q)
        assert len(data) == 5 and data[:4] == (q, levels, 1, q), data
        print(data, flush=True)
