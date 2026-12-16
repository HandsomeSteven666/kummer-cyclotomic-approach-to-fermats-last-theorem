"""Exact three-side sieve for the original coordinates of a second-case point."""

from argparse import ArgumentParser
from functools import lru_cache
from math import comb, isqrt, prod

from flint import nmod_poly
from sympy import n_order, primerange


def sieve(p, q):
    if q == p or q % (p*p) == 1:
        raise ValueError("this implementation leaves the wild and split Wieferich cases aside")
    f = int(n_order(q, p))
    exponent = (q**f-1)//p
    delta = exponent % p
    modulus = nmod_poly([1]*p, q).factor()[1][0][0]
    assert modulus.degree() == f
    eta = nmod_poly([0, 1], q) % modulus
    roots = [nmod_poly([1], q)]
    for _ in range(1, p):
        roots.append(roots[-1]*eta % modulus)
    log_mu = {tuple(z): j for j, z in enumerate(roots)}
    assert len(log_mu) == p
    unit_indices = set(range(1, p))
    orbits = []
    while unit_indices:
        j = min(unit_indices)
        orbits.append((j, pow(j, -1, p)))
        unit_indices.difference_update(j*pow(q, k, p) % p for k in range(f))

    @lru_cache(maxsize=None)
    def kappa(t):
        if t is None:
            return -delta % p
        if t == 0:
            return delta
        if t in (1, q-1):
            return 0
        inverse = pow(t, -1, q)
        if inverse < t:
            return -kappa(inverse) % p
        value = 0
        for j, weight in orbits:
            residue = (t-roots[j]).pow_mod(exponent, modulus)
            value += weight*log_mu[tuple(residue)]
        return (-delta-2*f*value) % p

    if q % p == 1:
        # The centre excludes coordinate zeros when delta is nonzero.
        assert delta != 0
        preimages = {}
        for t in range(1, q):
            preimages.setdefault(pow(t, p, q), []).append(t)
        pairs = []
        for v, candidates in preimages.items():
            complements = preimages.get((1-v) % q, ())
            if not complements:
                continue
            for t in candidates:
                if kappa(t) != -delta % p:
                    continue
                for w in complements:
                    centre = -t*pow(w, -1, q) % q
                    if kappa(w) == -delta % p and kappa(centre) == 0:
                        pairs.append((t, w))
        return delta, sorted(pairs), kappa
    root_exponent = pow(p, -1, q-1) if q > 2 else 1
    pairs = []
    for t in range(q):
        w = pow((1-pow(t, p, q)) % q, root_exponent, q)
        if kappa(t) != -delta % p or kappa(w) != -delta % p:
            continue
        centre = (-t*pow(w, -1, q)) % q if w else None
        if kappa(centre) == 0:
            pairs.append((t, w))
    return delta, pairs, kappa


def split_centre_at_poles(p, q):
    exponent = (q-1)//p
    eta = next(pow(t, exponent, q) for t in range(2, q)
               if pow(t, exponent, q) != 1)
    roots = [pow(eta, k, q) for k in range(p)]
    powers = {z: k for k, z in enumerate(roots)}
    survivors = []
    # Direct q-adic comparison with the local equation u^p=1+q^p.
    mod = q**(p+2)
    local_eta = pow(eta, q**(p+1), mod)
    local_roots = [pow(local_eta, k, mod) for k in range(p)]
    assert pow(local_eta, p, mod) == 1
    for j in range(1, p):
        value = pow(eta, -1, q)
        for k in range(1, p):
            base = roots[j]*pow(p, -1, q) if j == k else roots[j]-roots[k]
            value = value*pow(base % q, -2*pow(k, -1, p) % p, q) % q
        reading = powers[pow(value, exponent, q)]

        u = local_roots[j]*(1+q**p*pow(p, -1, mod)) % mod
        assert pow(u, p, mod) == (1+q**p) % mod
        units = {}
        for k in range(1, p):
            gap = u-local_roots[k]
            if k == j:
                assert gap % (q**p) == 0 and gap % (q**(p+1))
                gap //= q**p
            units[k] = gap % q
        direct = pow(eta, -1, q)
        for k in range(1, p):
            ratio = units[k]*pow(units[p-k], -1, q) % q
            direct = direct*pow(ratio, -pow(k, -1, p) % p, q) % q
        assert powers[pow(direct, exponent, q)] == reading
        if reading == 0:
            survivors.append((j, roots[j]))
    return eta, survivors


def main():
    parser = ArgumentParser()
    parser.add_argument("--bound", type=int, default=311)
    parser.add_argument("--first-nonzero", type=int, default=0,
                        help="search up to q for a surviving p=59 pair with delta nonzero")
    args = parser.parse_args()
    from verify_four_cyclotomic_cofactors_at_each_root_layer import auxiliary_symbol

    small_primes = list(primerange(2, 32))
    for p in (37, 59, 67, 101, 103, 131, 149):
        for q in small_primes:
            delta, pairs, kappa = sieve(p, q)
            assert not pairs, (p, q, delta, pairs)
            for t in range(q):
                assert auxiliary_symbol(p, q, t)[1] == kappa(t), (p, q, t)
        print(f"p={p}: all {len(small_primes)} q<=31 forced", flush=True)
    print("product for q<=31:", prod(small_primes), flush=True)

    forced, survivors, skipped = [], [], []
    for q in primerange(2, args.bound+1):
        if q == 59 or q % 59 == 1:
            skipped.append(q)
            continue
        delta, pairs, _ = sieve(59, q)
        if pairs:
            survivors.append((q, delta, len(pairs), pairs[:3]))
        else:
            forced.append(q)
    print(f"p=59 q<={args.bound} forced ({len(forced)}): {forced}", flush=True)
    print("excluded from test:", skipped, flush=True)
    print("surviving q (q,delta,count,first pairs):", survivors, flush=True)
    print("forced product:", prod(forced), flush=True)
    if args.bound >= 311:
        assert [q for q in forced if q <= 311] == [
            q for q in primerange(2, 312) if q not in (53, 59, 137, 277)]
        assert [row for row in survivors if row[0] <= 311] == [
            (53, 0, 2, [(0, 1), (1, 0)]), (137, 0, 2, [(0, 1), (1, 0)]),
            (277, 14, 1, [(149, 149)])]
        for q in (53, 137, 277):
            _, _, kappa = sieve(59, q)
            for t in range(q):
                assert auxiliary_symbol(59, q, t)[1] == kappa(t)

    # A nonzero-delta survivor also tests the signs on a genuine unit triple.
    for p in (5, 7, 11):
        for q in primerange(2, 450):
            if q == p or q % p == 1:
                continue
            delta, pairs, kappa = sieve(p, q)
            if delta and pairs:
                t, w = pairs[0]
                z = -t*pow(w, -1, q) % q
                assert all(auxiliary_symbol(p, q, v)[1] == kappa(v) for v in (t, w, z))
                print(f"nonempty p={p}, q={q}: delta={delta}, "
                      f"(t,w,z)={(t,w,z)}, symbols={tuple(kappa(v) for v in (t,w,z))}",
                      flush=True)
                break
    if args.first_nonzero:
        for q in primerange(2, args.first_nonzero+1):
            if q == 59 or q % 59 == 1:
                continue
            delta, pairs, _ = sieve(59, q)
            if delta and pairs:
                print("p=59 first nonzero-delta survivors:", q, delta, pairs, flush=True)
                break
    for q in (709, 827, 1063, 1181, 1889, 2243):
        delta, pairs, kappa = sieve(59, q)
        assert not pairs
        eta, poles = split_centre_at_poles(59, q)
        assert poles == ([(9, 418), (50, 178)] if q == 1181 else [])
        root_values = {pow(eta, j, q) for j in range(59)}
        pth_powers = {pow(x, 59, q) for x in range(1, q)}
        assert root_values & pth_powers == {1} and (q-1) % 59**2
        assert all(u not in pth_powers for _, u in poles)
        print(f"split q={q}, p=59: delta={delta}, eta={eta}, "
              f"central derivative only={poles}; original coordinate ratio=1", flush=True)
        if q == 709:
            roots_a = [t for t in range(q) if pow(t, 59, q) == 228 and kappa(t) == 47]
            roots_b = [t for t in range(q) if pow(t, 59, q) == 482 and kappa(t) == 47]
            assert roots_a == [142, 179] and roots_b == [193, 295]
            assert [kappa(-t*pow(w, -1, q) % q) for t in roots_a for w in roots_b] == [
                15, 32, 37, 1]


def verify_llv_59():
    p, prime = 59, 709
    for value in (p, prime):
        assert all(value % j for j in range(2, isqrt(value)+1))
    assert prime == 12*p+1 < p*p-p and pow(2, 12, prime) == 551
    bernoulli = [1]
    for n in range(1, 57):
        total = sum(comb(n+1, j)*bernoulli[j] for j in range(n))
        bernoulli.append(-total*pow(n+1, -1, p) % p)
    assert bernoulli[2::2] == [10,57,52,57,26,49,11,43,20,16,48,22,28,7,
                               28,2,50,45,17,6,57,0,1,30,26,44,12,31]
    assert [j for j in range(2, p-1, 2) if not bernoulli[j]] == [44]
    w = pow(2, 6, prime)
    sine = prod(pow((pow(w, j, prime)-pow(w, -j, prime)) % prime,
                    j**14, prime) for j in range(1, 30)) % prime
    assert sine == 319 and pow(sine, 12, prime) == 645
    print("LLV certificate: p=59, irregular weight=44, Q=319, Q^12=645 mod 709.")


if __name__ == "__main__":
    verify_llv_59()
    main()
