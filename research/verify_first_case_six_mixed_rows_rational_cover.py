"""Independently cover the orbit domain using only Python integers.

Points and complex disk radii are stored in units of 2**-72. Integer floor
division rounds centers down coordinatewise. Each disk operation adds a
radius covering that rounding. Weight proposals, as well as their separate
strict verification, use integer arithmetic. No tree or weights are input.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt


S = 1 << 72
LENGTH = 40
MOMENTS = ((1, 2), (1, 3), (2, 3), (1, 4), (2, 4),
           (1, 5), (2, 5), (3, 5), (3, 4))
ONE = (S, 0)


def ceil_ratio(a, b):
    assert a >= 0 and b > 0
    return (a+b-1)//b


def upper_norm(z):
    square = z[0]*z[0]+z[1]*z[1]
    floor = isqrt(square)
    return floor+(floor*floor != square)


def lower_norm(z):
    return isqrt(z[0]*z[0]+z[1]*z[1])


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def mul(a, b):
    return ((a[0]*b[0]-a[1]*b[1])//S, (a[0]*b[1]+a[1]*b[0])//S)


def div(a, b):
    norm = b[0]*b[0]+b[1]*b[1]
    return ((a[0]*b[0]+a[1]*b[1])*S//norm, (a[1]*b[0]-a[0]*b[1])*S//norm)


class Disk:
    __slots__ = ("c", "r")

    def __init__(self, c, r=0):
        self.c, self.r = c, r

    def __add__(self, other):
        return Disk(add(self.c, other.c), self.r+other.r)

    def __sub__(self, other):
        return Disk(sub(self.c, other.c), self.r+other.r)

    def __mul__(self, other):
        propagated = (upper_norm(self.c)*other.r + upper_norm(other.c)*self.r
                      + self.r*other.r)
        return Disk(mul(self.c, other.c), 2+ceil_ratio(propagated, S))

    def reciprocal(self):
        lo = lower_norm(self.c)
        if lo <= self.r:
            return None
        error = 2+ceil_ratio(self.r*S*S, lo*(lo-self.r))
        return Disk(div(ONE, self.c), error)

    def modulus_upper(self):
        return upper_norm(self.c)+self.r


def norm_small(z, w):
    one = Disk(ONE)
    product = z*w
    inverse = product.reciprocal()
    if inverse is None:
        return False
    a = one-product
    j = a*a*a*inverse*inverse
    h = j-one
    # Product of upper absolute values. The integer polynomial has degree 11;
    # here its four displayed factors contribute 4+1+2+1 scaled moduli.
    bound = (j.modulus_upper()**4 * h.modulus_upper()
             * (j*h+one).modulus_upper()**2 * (h*h+one).modulus_upper())
    return bound < S**8


def propose_weights(powers, ids):
    """Approximate moment elimination. The caller checks each proposal afresh."""
    if len(ids) == 2:
        yield [(S//2, 0), (S//2, 0)]
        for k in range(1, 7):
            a, b = [powers[i][k] for i in ids]
            if a != b:
                c = div(b, sub(b, a))
                yield [c, sub(ONE, c)]
        return
    for k, m in MOMENTS:
        a, b, c = [powers[i][k] for i in ids]
        d, e, f = [powers[i][m] for i in ids]
        cross = [sub(mul(b, f), mul(c, e)), sub(mul(c, d), mul(a, f)),
                 sub(mul(a, e), mul(b, d))]
        total = add(add(cross[0], cross[1]), cross[2])
        if total != (0, 0):
            c0, c1 = div(cross[0], total), div(cross[1], total)
            yield [c0, c1, sub(ONE, add(c0, c1))]


def confirm_weights(powers, ids, weights, tails, limit):
    assert sum(c[0] for c in weights) == S and sum(c[1] for c in weights) == 0
    norms = [upper_norm(c) for c in weights]
    total = sum(ceil_ratio(a*tails[i], S) for a, i in zip(norms, ids))
    # Truncation in each center product costs <2/S. For a disk center of
    # modulus <1 the error of its k-th computed power is at most 2k/S.
    mass = sum(norms)
    for k in range(1, LENGTH+1):
        if total >= limit:
            return False
        real = imag = 0
        for c, i in zip(weights, ids):
            ar, ai = mul(c, powers[i][k])
            real += ar
            imag += ai
        total += upper_norm((real, imag)) + 2*len(ids) + ceil_ratio(2*k*mass, S)
    return total < limit


def weighted(z, w, wmin, max_cost=S):
    assert wmin > 0
    quotient = div((-z.c[0], -z.c[1]), w.c)
    # z/(1-z)=1/(1-z)-1, so only one displacement appears in the numerator.
    qerror = 2+ceil_ratio(z.r*S*S, lower_norm(w.c)*wmin)
    nodes = [z, w, Disk(quotient, qerror)]
    powers, tails = {}, {}
    for i, node in enumerate(nodes):
        radius, delta = upper_norm(node.c), node.r
        if radius+delta >= S:
            continue
        values = [ONE]
        for _ in range(LENGTH):
            values.append(mul(values[-1], node.c))
        powers[i] = values
        geometric = ceil_ratio(radius**(LENGTH+1), S**(LENGTH-1)*(S-radius))
        derivative = ceil_ratio(delta*S*S, (S-radius-delta)**2)
        tails[i] = geometric+derivative
    for size in (2, 3):
        for ids in combinations(powers, size):
            for weights in propose_weights(powers, ids):
                if confirm_weights(powers, ids, weights, tails, max_cost):
                    return True
    return False


def certify(level, column, row):
    dx = S >> (level+2)
    dy = 2*dx
    x, y = (2*column+1)*dx, (2*row+1)*dy
    wmin2 = (S-x-dx)**2 + (y-dy)**2
    if wmin2 > S*S:
        return "outside"
    zmax2, wmax2 = (x+dx)**2+(y+dy)**2, (S-x+dx)**2+(y+dy)**2
    if 4*min(zmax2, wmax2) < S*S or 4*zmax2 < wmin2:
        return "one root"
    if 32**2*((S//2-x+dx)**2+(y+dy)**2) < S*S:
        return "divided difference"
    delta = upper_norm((dx, dy))
    z, w = Disk((x, y), delta), Disk((S-x, -y), delta)
    if norm_small(z, w):
        return "integer polynomial"
    if wmin2 and weighted(z, w, isqrt(wmin2)):
        return "weighted roots"
    return None


def verify_cover():
    # By induction the union of the four closed children is the parent.
    # The initial cell is [0,1/2] x [0,1]. No precomputed cell is skipped.
    stack = [(0, 0, 0)]
    leaves = Counter()
    maximum = branches = area = 0
    while stack:
        l, x, y = stack.pop()
        maximum = max(maximum, l)
        reason = certify(l, x, y)
        if reason:
            leaves[reason] += 1
            area += 4**(26-l)
            continue
        if l >= 26:
            raise ArithmeticError(("uncovered closed rectangle", l, x, y))
        branches += 1
        stack.extend((l+1, 2*x+i, 2*y+j) for i in (0, 1) for j in (0, 1))
    assert sum(leaves.values()) == 3*branches+1
    assert area == 4**26
    print("Integer-only cover", dict(leaves), "leaves", sum(leaves.values()),
          "maximum depth", maximum, "branches", branches)


def rational_disk(real, imag, denominator=1):
    """Enclose a single Gaussian rational in a disk on the binary grid."""
    x, rx = divmod(real*S, denominator)
    y, ry = divmod(imag*S, denominator)
    return Disk((x, y), int(bool(rx))+int(bool(ry)))


def isolate(coefficients, center):
    """Isolate one root by Taylor expansion and the strict Rouche test."""
    radius = S >> 28
    exact_center = Disk(center.c)
    powers = [Disk(ONE)]
    for _ in coefficients[1:]:
        powers.append(powers[-1]*exact_center)
    coefficients_at_center = []
    for k in range(len(coefficients)):
        s = Disk((0, 0))
        for j, (a, b) in enumerate(coefficients[k:], k):
            c = comb(j, k)
            s += Disk((S*a*c, S*b*c))*powers[j-k]
        coefficients_at_center.append(s)
    rho = Fraction(radius, S)
    linear = coefficients_at_center[1]
    lower = (lower_norm(linear.c)-linear.r)*rho
    upper = coefficients_at_center[0].modulus_upper()
    upper += sum(a.modulus_upper()*rho**j for j, a in enumerate(coefficients_at_center[2:], 2))
    assert 0 < lower and upper < lower
    return Disk(center.c, radius)


def invariant_polynomial(real, imag):
    return [(1, 0), (-3, 0), (6-real, -imag), (-7+2*real, 2*imag),
            (6-real, -imag), (-3, 0), (1, 0)]


def orbit(z):
    w = Disk(ONE)-z
    iz, iw = z.reciprocal(), w.reciprocal()
    assert iz is not None and iw is not None
    negative_one = Disk((-S, 0))
    points = [z, w, iz, iw, negative_one*w*iz, negative_one*z*iw]
    for a, b in combinations(points, 2):
        assert lower_norm(sub(a.c, b.c)) > a.r+b.r
    return points


def three_node_residuals():
    quartic = [(1, 0), (-3, 0), (5, 0), (-3, 0), (1, 0)]
    cases = (
        (quartic, (378255585875, 440596998966), 994, "J=(1-i sqrt(3))/2"),
        (invariant_polynomial(1, 1), (399279830053, -392540009272), 954, "J=1+i"),
    )
    for polynomial, (x, y), upper, label in cases:
        z = isolate(polynomial, rational_disk(x, y, 10**12))
        points = orbit(z)
        if polynomial == quartic:
            # From y=z+1/z, y^2-3y+3=0 and J=y-1; select the lower half-plane.
            trace = z+points[2]
            assert trace.c[1]+trace.r < 0
        w = Disk(ONE)-z
        assert weighted(z, w, lower_norm(w.c)-w.r, S*upper//1000)
        print(label, "and conjugate: strict row cost <", Fraction(upper, 1000))


def rational_one_residual():
    z = isolate(invariant_polynomial(1, 0), rational_disk(500000000000, 424452245844, 10**12))
    assert z.c[0] == S//2 and z.c[1] > z.r
    # Conjugation followed by z -> 1-z preserves both the polynomial and
    # this isolating disk. Its unique root therefore has real part 1/2.
    orbit(z)
    r = Fraction(z.modulus_upper(), S)
    assert r*r < Fraction(1, 2)
    alpha, gamma = rational_disk(5, 1, 5), rational_disk(-4, -3, 10)
    ca, cg = Fraction(alpha.modulus_upper(), S), Fraction(gamma.modulus_upper(), S)
    assert ca*r*r/(1-r*r) < Fraction(78, 100)
    discount = Fraction(9588, 10000)
    assert r < discount**10
    powers = [Disk(ONE)]
    for _ in range(119):
        powers.append(powers[-1]*z)
    a = [alpha*value for value in powers]
    c = [gamma*value for value in powers]
    def abs_real(value):
        return Fraction(abs(value.c[0])+value.r, S)
    first = sum(abs_real(a[k])*discount**k for k in range(1, 85))
    first += ca*(discount*r)**85/(1-discount*r)
    assert first < Fraction(911, 1000)
    second = sum(abs_real(a[m-1] if m%2 else a[m-1]+c[m//2-1]) for m in range(2, 121))
    second += (ca*r**120+cg*r**60)/(1-r)
    truncated = (ca+cg)*r**10/(1-r)
    assert second < Fraction(919, 1000) and truncated < Fraction(66, 1000)
    assert second+truncated < 1
    print("J=1: parity bound < 0.78, large-index bound < 0.911,"
          " doubled-row bound < 0.919+0.066")


def prime_field_rank(rows, p):
    pivots = {}
    for row in rows:
        for i in sorted(pivots):
            scale = row[i]
            if scale:
                row = [(a-scale*b)%p for a, b in zip(row, pivots[i])]
        leading = next((i for i, a in enumerate(row) if a), None)
        if leading is not None:
            scale = pow(row[leading], -1, p)
            pivots[leading] = [a*scale%p for a in row]
    return len(pivots)


def small_denominators():
    p = 59
    for n, (x, t) in enumerate(((7, 36), (2, 24), (9, 19), (4, 36),
                                (19, 36), (3, 41), (4, 19)), 4):
        assert pow(x, n, p)*t%p == 1 and ((t*t-t+1)**3-t*t*(1-t)**2)%p == 0
        w = (1-t)%p
        nodes = {t, w, pow(t, -1, p), pow(w, -1, p),
                 -t*pow(w, -1, p)%p, -w*pow(t, -1, p)%p}
        assert len(nodes) == 6
        units = [s for s in range(1, n) if gcd(s, n) == 1]
        rows = []
        for b in units:
            for u in nodes | {t*v%p for v in nodes}:
                z = pow(x, b, p)*u%p
                rows.append([pow(z, (j*pow(b, -1, n))%n, p) for j in units])
        assert prime_field_rank(rows, p) == len(units)
    print("J=1: direct mixed-matrix ranks also verified modulo 59 for n=4..10")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that every certificate check is enabled.")
    verify_cover()
    three_node_residuals()
    rational_one_residual()
    small_denominators()


if __name__ == "__main__":
    main()
