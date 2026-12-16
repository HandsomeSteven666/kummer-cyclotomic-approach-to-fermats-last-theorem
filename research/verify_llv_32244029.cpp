// Two evaluations of the Lehmer--Lehmer--Vandiver unit at the two published
// irregular indices. The list of indices is an input to this calculation.
#include <cassert>
#include <cstdint>
#include <iostream>

using Integer = std::uint64_t;
constexpr Integer p = 32244029, e = 24, q = e * p + 1;

template<Integer mod>
Integer power(Integer base, Integer exponent) {
    Integer result = 1;
    while (exponent) {
        if (exponent % 2) result = result * base % mod;
        base = base * base % mod;
        exponent /= 2;
    }
    return result;
}

bool prime(Integer n) {
    if (n < 2) return false;
    for (Integer d = 2; d <= n / d; ++d)
        if (n % d == 0) return false;
    return true;
}

void certificate(Integer k, Integer published) {
    const Integer w = power<q>(2, e / 2);
    const Integer inverse_w = power<q>(w, q - 2);
    const Integer xi = w * w % q;
    Integer wj = 1, invj = 1, xij = 1;
    Integer sine = 1, shifted = 1, correction = 0;
    for (Integer j = 1; j <= (p - 1) / 2; ++j) {
        wj = wj * w % q;
        invj = invj * inverse_w % q;
        xij = xij * xi % q;
        assert(xij != 1);
        // Full exponent modulo q-1, so sine is Q_k itself.
        Integer full = power<q - 1>(j, p - 1 - k);
        sine = sine * power<q>((wj + q - invj) % q, full) % q;
        // For the second evaluation take the e-th power at the end.
        // All exponents may now be reduced modulo p, including the shift.
        Integer reduced = power<p>(j, p - 1 - k);
        shifted = shifted * power<q>(xij - 1, reduced) % q;
        correction = (correction + j * reduced) % p;
    }
    Integer value = power<q>(sine, e);
    Integer second = power<q>(shifted, e) * power<q>(inverse_w, e * correction) % q;
    assert(value == second && value == published && value != 1);
    std::cout << "k=" << k << " Q=" << sine << " shifted=" << shifted
              << " correction=" << correction << " Q^24=" << value << '\n';
}

int main() {
    static_assert(q * q < (Integer(1) << 63));
    assert(prime(p) && prime(q) && q < p * (p - 1));
    assert(power<q>(2, e) != 1);
    for (Integer multiplier = 2; multiplier < e; multiplier += 2)
        assert(!prime(multiplier * p + 1));
    certificate(5790684, 673888490);
    certificate(31209102, 514359784);
}
