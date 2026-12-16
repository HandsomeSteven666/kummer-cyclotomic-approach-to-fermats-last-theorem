"""Check the character sums and exact Golod--Shafarevich budgets."""

from fractions import Fraction as F
from itertools import combinations, product


def budget(n_generators, width, rank_threshold, orbits, single_t):
    t = single_t
    large_rank = (1-rank_threshold*t
                  + (rank_threshold+1+orbits)*t*t/(1-t) + t*t)
    assert -t+t*t/(1-t) < 0
    t = F(2, n_generators)
    sum_n = t*t*(2-t)/(1-t)**2
    sum_one = t*t/(1-t)
    small_rank = (1-n_generators*t
                  + (rank_threshold+orbits)*(width*sum_n+sum_one) + t*t)
    assert small_rank < 0 and large_rank < 0
    # Independent finite geometric expansion plus its exact analytic tail.
    h = 20
    series = sum((width*n+1)*t**n for n in range(2, h))
    tail = t**h*((width*h+1)/(1-t)+width*t/(1-t)**2)
    assert series+tail == width*sum_n+sum_one
    return large_rank, small_rank


def direct_supports():
    count = 0
    for e in (6, 10, 16, 22, 36, 58):
        source = list(range(3, min(e, 19), 2))
        for length in range(1, min(5, len(source))+1):
            for S in combinations(source, length):
                current = {0}
                width = (max(S)-min(S))//2
                for n in range(1, 13):
                    current = {(i+j) % e for i in current for j in S}
                    assert len(current) <= n*width+1
                    assert all(v % 2 == n % 2 for v in current)
                    count += 1
    return count


def heisenberg_coset(modulus):
    # Complex conjugation acts here by (x,y,z) -> (-x,-y,z). Compute fixed
    # points and involutions in its coset separately using the matrix law.
    def multiply(left, right):
        x, y, z = left
        X, Y, Z = right
        return ((x+X) % modulus, (y+Y) % modulus, (z+Z+x*Y) % modulus)

    centralizer = involutions = 0
    for h in product(range(modulus), repeat=3):
        x, y, z = h
        conjugate = (-x % modulus, -y % modulus, z)
        centralizer += h == conjugate
        involutions += multiply(h, conjugate) == (0, 0, 0)
    assert centralizer == modulus
    assert involutions*centralizer == modulus**3
    return F(involutions, modulus**3)


def eigenlifts_in_heisenberg_groups():
    # Coordinates are upper triangular (1,2), (2,3), (1,3) entries.
    count = 0
    for p in (5, 7, 11, 13, 17, 19, 23):
        z = next(k for k in range(2, p) if len({pow(k, i, p) for i in range(p-1)}) == p-1)
        u, v = z, pow(z, 2, p)
        w = u*v % p
        def product(x, y):
            a, b, c = x
            d, e, f = y
            return ((a+d) % p, (b+e) % p, (c+f+a*e) % p)
        def power(x, n):
            n %= p
            a, b, c = x
            return (n*a % p, n*b % p, (n*c+n*(n-1)//2*a*b) % p)
        for eta in range(1, p):
            for theta in range(1, p):
                def delta(x):
                    a, b, c = x
                    return (u*a % p, v*b % p,
                            (w*c+(u-w)*eta*a+(v-w)*theta*b) % p)
                chosen = []
                for a, b, eigen in ((1,0,u), (0,1,v)):
                    x = (a,b,0)
                    center_sum = 0
                    for _ in range(p-1):
                        center_sum += x[2]
                        x = power(delta(x), pow(eigen,-1,p))
                    assert x == (a,b,0)
                    lift = (a, b, center_sum*pow(p-1,-1,p) % p)
                    assert delta(lift) == power(lift, eigen)
                    chosen.append(lift)
                x, y = chosen
                comm = product(product(x,y),product(power(x,-1),power(y,-1)))
                assert comm == (0,0,1) and delta(comm) == power(comm,w)
                count += 1
    return count


if __name__ == "__main__":
    for window, threshold, expected in [(151, 35, (558, 719)), (2523, 595, (176118, 178537))]:
        single = threshold*(threshold-1)//2-threshold-2
        interval = window*(window-1)//2-threshold*(2*window+1)-1
        assert (single, interval) == expected
    print("class-two fixed-space bounds:", 558, 176118)
    general = budget(151,151,10,8,F(1,5))
    harmonic = budget(2523,2523,37,277,F(1,18))
    assert general == (F(-1,100), F(-11994669,506205001))
    assert harmonic == (F(-127,5508), F(-120423090221,40455743993289))
    print("orbit-independent and three-point budgets", general, harmonic)
    print("explicit graded additive-support checks", direct_supports())
    print("nonabelian equivariant-lift checks", eigenlifts_in_heisenberg_groups())
    print("involutions in the conjugation coset:", [heisenberg_coset(n) for n in (3, 5, 7, 9, 25)])
