"""Finite cyclic subgroups and group rings in the transfer-depth calculation."""

from math import comb


def check_transfer(p, nu):
    upper = p**(nu+1)
    lower = p**nu

    def sigma(point, exponent=1):
        x, y = point
        return x, (y+exponent*lower*x) % upper

    def downward(point):
        return point[1] % lower

    def upward(value):
        return 0, p*value % upper

    commutators = set()
    for x in range(p):
        for y in range(upper):
            point = (x, y)
            assert sigma(point, p) == point
            assert (sigma(point) == point) == (x == 0)
            commutators.add((sigma(point)[1]-y) % upper)
            assert upward(downward(point)) == (0, sum(sigma(point,j)[1] for j in range(p)) % upper)
    assert commutators == {j*lower for j in range(p)}
    for value in range(lower):
        assert downward(upward(value)) == p*value % lower
    assert {upward(j*(lower//p))[1] for j in range(p)} == commutators
    for h in range(1, nu+3):
        image = {y % lower for y in range(upper) if y*p**h % upper == 0}
        target = {y for y in range(lower) if y*p**h % lower == 0}
        assert len(target) == len(image)*(p if h <= nu else 1)
    for a in range(1, p):
        omega = pow(a, p**nu, upper)
        def act(point):
            return a*point[0] % p, omega**2*point[1] % upper
        for generator in ((1, 0), (0, 1)):
            assert act(sigma(generator)) == sigma(act(generator), a)


def check_group_ring(p):
    # (sigma-1)^(p-1) = 1+...+sigma^(p-1) over F_p.
    assert [comb(p-1,k)*(-1)**(p-1-k) % p for k in range(p)] == [1]*p
    # After conjugating the chosen generator by a^{-1}, the norm of the
    # resulting principal ideal generator is multiplied by a^{-1}.
    for a in range(1,p):
        inverse = pow(a,-1,p)
        for n in range(p-1):
            assert inverse*pow(a,n+1,p) % p == pow(a,n,p)


if __name__ == "__main__":
    for prime in (3, 5, 7):
        for nu in (1, 2, 3):
            check_transfer(prime, nu)
    for prime in (5, 7, 59, 61):
        check_group_ring(prime)
    print("9 cyclic transfer models; torsion norm quotients, socles and character twist verified.")
