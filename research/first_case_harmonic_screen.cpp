// Exhaust H_2 modulo p^2 for 5 <= p <= bound, without Bernoulli input tables.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using U = std::uint64_t;

U power(U x, U exponent, U modulus) {
    U result = 1;
    while (exponent != 0) {
        if (exponent % 2) result = result*x % modulus;
        x = x*x % modulus;
        exponent /= 2;
    }
    return result;
}

U generator(U p) {
    U order = p-1, rest = order;
    std::vector<U> factors;
    for (U q = 2; q*q <= rest; ++q) {
        if (rest % q != 0) continue;
        factors.push_back(q);
        while (rest % q == 0) rest /= q;
    }
    if (rest > 1) factors.push_back(rest);
    for (U g = 2; g < p; ++g) {
        bool good = true;
        for (U q : factors)
            if (power(g, order/q, p) == 1) good = false;
        if (good) return g;
    }
    return 0;
}

U half_inverse_cubes(U p) {
    const U g = generator(p);
    if (g == 0) std::abort();
    const U step = power(g, p-4, p);
    U a = 1, inverse_cube = 1, sum = 0;
    for (U j = 0; j < p-1; ++j) {
        if (a <= (p-1)/2) sum += inverse_cube;
        a = a*g % p;
        inverse_cube = inverse_cube*step % p;
    }
    return sum % p;
}

int main(int argc, char** argv) {
    const U bound = argc == 2 ? std::strtoull(argv[1], nullptr, 10) : 100000;
    if (bound < 5 || bound > 1000000) return 2;
    std::vector<bool> composite(bound+1, false);
    for (U d = 2; d*d <= bound; ++d)
        if (!composite[d])
            for (U n = d*d; n <= bound; n += d) composite[n] = true;
    std::vector<U> inverses(bound/2+1);
    inverses[1] = 1;
    U tested = 0, pairs = 0;
    for (U p = 5; p <= bound; p += 2) {
        if (composite[p]) continue;
        ++tested;
        U sum = 0;
        const U h = (p-1)/2, m = p*p;
        pairs += h;
        for (U a = 1; a <= h; ++a) {
            if (a > 1) inverses[a] = p-(p/a)*inverses[p%a]%p;
            const U inv = inverses[a];
            const U quotient = (a*inv-1)/p;
            const U correction = (p-inv*quotient%p)%p;
            // a^-1 = inv + p*correction; (p-a)^-1 = -a^-1 - p*a^-2 mod p^2.
            const U high = (4*inv*correction + 2*(inv*inv%p)*inv)%p;
            sum = (sum+2*inv*inv+p*high)%m;
        }
        if (sum % p != 0) return 3;
        // Independently use the orbit of a primitive root and the doubling permutation.
        if ((3*(sum/p)+half_inverse_cubes(p)) % p != 0) return 4;
        if (sum == 0) std::cout << "survivor " << p << '\n';
    }
    std::cout << "tested " << tested << "\npairs " << pairs << '\n';
}
