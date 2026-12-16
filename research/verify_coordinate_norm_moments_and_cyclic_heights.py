"""Finite group checks for the coordinate norm and cyclic lifting arguments."""
from itertools import combinations, product
from sympy import primerange, primitive_root


def orbit_moments():
    count = 0
    for p in (3, 5):
        for coefficients in product(range(p), repeat=p):
            d = 2
            valuations = [d + coefficients[(i-1) % p] - coefficients[i]
                          for i in range(p)]
            target = sum(coefficients) % p
            assert sum(valuations) == p*d
            for shift in range(p):
                assert sum(j*valuations[(j+shift) % p] for j in range(p)) % p == target
            if target:
                assert sum(value % p != 0 for value in valuations) >= 2
            count += 1
    return count


def cyclic_lifts():
    count = 0
    for p in (3, 5):
        for m in (2, 3, 4):
            modulus = p**m
            wild_values = {(-p*x) % modulus for x in range(1, modulus, p)}
            images = {}
            for depth in range(4):
                possible = [x for x in range(0, modulus, p) if p**depth*x % modulus == 0]
                for coefficient in (0, 1, p):
                    images[depth, coefficient] = {coefficient*x % modulus for x in possible}
            for (a, values), (b, others) in product(images.items(), repeat=2):
                solvable = any((x+y) % modulus in wild_values for x, y in product(values, others))
                axes = (a, b)
                predicted = any(depth >= m-1 and coefficient % p for depth, coefficient in axes)
                assert solvable == predicted
                count += 1
    return count


def at_most_two_places():
    p = 3
    orders = (3, 9, 9)
    count = need_two = 0
    for z in product(*[range(0, order, order//p) for order in orders]):
        for w in product(*[range(order) for order in orders]):
            possible = [{c for c in range(max(orders)) if c*y % order == x}
                        for x, y, order in zip(z, w, orders)]
            all_places = set.intersection(*possible)
            one_suffices = any(not allowed for allowed in possible)
            pair_suffices = any(not (left & right) for left, right in combinations(possible, 2))
            assert bool(all_places) == (not pair_suffices)
            need_two += int(not all_places and not one_suffices)
            count += 1
    assert need_two > 0
    return count, need_two


def angular_moments():
    primes = weight_one_split = both_moments_zero = phase_trials = 0
    for p in (5, 7, 11, 13, 17, 19, 59):
        squared = sum(i*i for i in range(1, p//3 + 1))
        assert 81*squared % p == (1 if p % 3 == 2 else -1) % p
        for ell in primerange(7, 7000):
            if (ell-1) % (3*p):
                continue
            gen = int(primitive_root(ell))
            exponent = (ell-1)//p
            zeta, rho = pow(gen, exponent, ell), pow(gen, (ell-1)//3, ell)
            table = {pow(zeta, i, ell): i for i in range(p)}

            def symbol(value):
                return table[pow(value % ell, exponent, ell)]

            phases = [pow(zeta, i, ell) for i in range(p)]
            c = [symbol(p * pow(rho, p-1, ell) * (2*pow(rho, p, ell)+1) * (rho-rho*rho))]
            c.extend(symbol((1-rho*x)*pow(1-x, -1, ell)) for x in phases[1:])
            m0, m1, m2 = (sum(pow(i, j, p)*y for i, y in enumerate(c)) % p
                          for j in range(3))
            plus = sum(i*symbol(1+rho*x) for i, x in enumerate(phases)) % p
            ordinary = sum(i*i*symbol(1-phases[i]) for i in range(1, p)) % p
            assert m0 == symbol(3)
            assert (3*m1 + 2*plus) % p == 0
            assert (18*m2 + 26*ordinary) % p == 0
            primes += 1
            if plus:
                continue
            weight_one_split += 1
            both_moments_zero += int(m2 == 0)
            values = [sum(j*j*c[(j-h) % p] for j in range(p)) % p for h in range(p)]
            assert all(values[h] == (h*h*m0+m2) % p for h in range(p))
            for x, y in product(range(p), repeat=2):
                if x == y == 0:
                    continue
                hs = (x, y, (-x-y) % p)
                i, j = next((i, j) for i, j in combinations(hs, 2) if (i*i-j*j) % p)
                inferred = (values[i]-values[j]) * pow(i*i-j*j, -1, p) % p
                assert inferred == symbol(3)
                phase_trials += 1
    assert 0 < both_moments_zero < weight_one_split < primes
    return primes, weight_one_split, both_moments_zero, phase_trials


if __name__ == "__main__":
    print("Split prime divisor configurations:", orbit_moments())
    print("Direct character lifting systems:", cyclic_lifts())
    print("Three-place localization systems; systems requiring two:", at_most_two_places())
    print("Residue fields, zero linear readings, joint zeros, nonzero phase triples:",
          angular_moments())
