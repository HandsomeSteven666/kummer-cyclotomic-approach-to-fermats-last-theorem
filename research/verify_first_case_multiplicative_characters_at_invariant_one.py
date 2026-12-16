"""Rational certificate for the two conjugate nodes above invariant one."""

from fractions import Fraction as Q


def equation(v):
    s = Q(1, 4) + v*v
    return (1-s)**3 - s*s


def projected_powers(a, b, v0, limit):
    # Real parts of (a+bi)*(1/2+iv0)^(m-1), indexed by m >= 1.
    s0 = Q(1, 4) + v0*v0
    values = [0, a, a/2 - b*v0]
    while len(values) <= limit:
        values.append(values[-1] - s0*values[-2])
    return values


def certify():
    v0, delta = Q(424452245843, 10**12), Q(1, 10**12)
    assert equation(v0) > 0 > equation(v0+delta)
    radius = Q(656, 1000)
    assert Q(1,4) + (v0+delta)**2 < radius**2
    alpha_bound, gamma_bound = Q(51,50), Q(1,2)
    assert alpha_bound**2 > 1 + Q(1,25)
    assert gamma_bound**2 == Q(2,5)**2 + Q(3,10)**2
    err = (alpha_bound+gamma_bound)*delta/(1-radius)**2
    a = projected_powers(Q(1), Q(1,5), v0, 120)
    c = projected_powers(-Q(2,5), -Q(3,10), v0, 120)
    first = sum(abs(a[m] + (c[m//2] if m % 2 == 0 else 0)) for m in range(2,121))
    tail = (alpha_bound*radius**120 + gamma_bound*radius**60)/(1-radius)
    assert first+tail+err < Q(919,1000)
    finite = {}
    for n in range(2,21):
        loss = sum(abs((a[m] if m < n else 0) +
                       (c[m//2] if m % 2 == 0 and m//2 < n else 0))
                   for m in range(2,2*n-1))
        finite[n] = loss+err
        assert finite[n] < Q(919,1000)
    omitted = (alpha_bound+gamma_bound)*radius**20/(1-radius)
    assert omitted < Q(1,1000)
    assert (1-Q(920,1000))/(alpha_bound+gamma_bound) > Q(1,20)
    disk = Q(1,250)
    assert Q(1,20) - disk/(1-radius-disk)**2 > Q(1,100)
    print("All computations and thresholds certified with fractions")
    print("Double-weight infinite tail bound:",float(first+tail+err))
    print("Worst truncation below 21:", max(finite,key=finite.get),float(max(finite.values())))
    print("Additional loss from n=21 onward:",float(omitted))


if __name__ == "__main__":
    certify()
