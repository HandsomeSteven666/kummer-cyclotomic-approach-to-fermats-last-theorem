"""Finite-field certificates for stable derivative rows and two-variable towers."""

from math import gcd

from flint import fmpz_poly, nmod_mat, nmod_poly


def multiplicative_order(t, modulus):
    v, k = t % modulus, 1
    while v != 1:
        v = v*t % modulus
        k += 1
    return k


def cutoff(prime, q):
    x = fmpz_poly([0, 1])
    polynomial = fmpz_poly.cyclotomic(q-1)
    k = polynomial.degree()
    vectors = []
    for t in range(q-1+k):
        remainder = x**t % polynomial
        vectors.append([int(remainder[j]) for j in range(k)])
    B = max(sum(map(abs, v)) for v in vectors[:q-1])
    J = 2*B+1
    H = max(abs(sum(c*J**j for j, c in enumerate(v))) for v in vectors[:q-1])
    D = 1+sum(max(sum(map(abs, v)) for v in vectors[j:j+k]) for j in range(k))
    return q*(4*B*H*2*prime*q*D)**k


def signed_rectangles():
    for prime, q, g, field_degree, expected in ((11, 13, 2, 12, 23), (13, 11, 2, 20, 30)):
        bound = cutoff(prime, q)
        assert q**expected <= bound < q**(expected+1)
        assert (prime**field_degree-1) % (q*(q-1)) == 0
        assert (prime**field_degree-1) % (q*q) != 0
        assert multiplicative_order(g, q*q) == q*(q-1)
        x = nmod_poly([0, 1], prime)
        for a in range(1, expected+1):
            n = q**a
            stride = q**max(0, a-2)
            size = (q-1)*(n//q)//stride
            block = [pow(g, stride*t, n) for t in range(size)]
            for k in range(prime-1):
                weights = [sum((-1)**h*pow((r+h*n) % prime, k or prime-1, prime)
                               for h in range(prime)) % prime for r in range(prime)]
                polynomial = nmod_poly([(-1)**(r%2)*weights[r % prime] % prime for r in block], prime)
                sign = 1 if k%2 == 0 else -1
                modulus = x**(size//2)+sign
                if a > 1:
                    modulus //= x**(size//(2*q))+sign
                assert polynomial.gcd(modulus).degree() == 0
        print(f"Characteristic {prime}, transversal prime {q}: {expected*(prime-1)} exact gcds.")


def cubic_primitive(prime, u, eta, field_degree, s, expected_start):
    q, g = 5, 2
    Q = q**s
    assert (prime**field_degree-1) % Q == 0 and (prime**field_degree-1) % (q*Q) != 0
    assert (prime-1) % (u-1) == 0
    x = nmod_poly([0, 1], prime)
    tame = next(t for t in range(2, prime) if multiplicative_order(t, prime) == u-1)
    primitive = next(t for t in range(2, u) if multiplicative_order(t, u) == u-1)
    n, level = 5, 1
    max_blocks = 0
    while n <= 18*u*u*Q**3:
        stride = q**max(0, level-1-s)
        size = (q-1)*(n//q)//stride
        modulus = x**size-1
        if level > 1:
            modulus //= x**(size//q)-1
        remainders = [modulus for _ in range(u-1)]
        weights = []
        for k in range(u-1):
            character = [0]*u
            for j in range(u-1):
                character[pow(primitive, j, u)] = pow(tame, j*k, prime)
            weights.append([sum(character[(r+t*n) % u]*pow(eta, (r+t*n)%3, prime)
                                for t in range(u)) % prime for r in range(3*u)])
        for j in range(min(stride, 512)):
            samples = [pow(g, j+t*stride, n) % (3*u) for t in range(size)]
            for k in range(u-1):
                polynomial = nmod_poly([weights[k][r] for r in samples], prime)
                remainders[k] = remainders[k].gcd(polynomial)
            if not any(p.degree() for p in remainders):
                break
        max_blocks = max(max_blocks, j+1)
        if level < expected_start:
            assert stride == 1
        else:
            assert not any(p.degree() for p in remainders)
        n *= 5
        level += 1
    print(f"Characteristic {prime}, cofactor {u}: primitive simple roots cleared from level "
          f"{expected_start} through {level-1}, using at most {max_blocks} short blocks.")


def rank_data(n, prime, eta):
    units = [j for j in range(1, n) if gcd(j, n) == 1]
    h = len(units)
    rows, derivative, all_first = [], [], []
    for b in units:
        inv = pow(b, -1, n)
        indices = [j*inv % n for j in units]
        rows.append([pow(eta, s%3, prime) for s in indices])
        derivative.append([s*pow(eta, s*(b+n)%3, prime) % prime for s in indices])
        all_first.append([s*pow(eta, s%3, prime) % prime for s in indices])
    return tuple(h-nmod_mat(r, prime).rank() for r in (rows, rows+[[1]*h]+derivative, rows+all_first))


if __name__ == "__main__":
    signed_rectangles()
    cubic_primitive(31, 11, 5, 2, 1, 2)
    cubic_primitive(7, 7, 2, 4, 2, 3)
    assert rank_data(55, 31, 5)[1] == 0
    for n, defects in ((35, 1), (175, 5), (245, 1), (1225, 5)):
        assert rank_data(n, 7, 2) == (defects, 0, 0)
    print("Verified the base and lifted ranks at 35, 55, 175, 245 and 1225.")
