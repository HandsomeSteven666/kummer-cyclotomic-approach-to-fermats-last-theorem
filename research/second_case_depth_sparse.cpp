// Exact sparse evaluation of t_k modulo p^2 on supplied irregular pairs.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;

Word multiply(Word a, Word b, Word modulus) {
    return static_cast<Word>(Wide(a) * b % modulus);
}

Word power(Word a, Word n, Word modulus) {
    Word value = 1;
    while (n != 0) {
        if (n % 2 != 0) value = multiply(value, a, modulus);
        a = multiply(a, a, modulus);
        n /= 2;
    }
    return value;
}

Word primitive_root(Word p) {
    std::vector<Word> factors;
    Word remaining = p - 1;
    for (Word d = 2; d * d <= remaining; ++d) {
        if (remaining % d != 0) continue;
        factors.push_back(d);
        do { remaining /= d; } while (remaining % d == 0);
    }
    if (remaining > 1) factors.push_back(remaining);
    for (Word g = 2; g < p; ++g) {
        bool primitive = true;
        for (Word d : factors) {
            if (power(g, (p - 1) / d, p) == 1) {
                primitive = false;
                break;
            }
        }
        if (primitive) return g;
    }
    throw std::runtime_error("No primitive root");
}

Word depth(Word p, Word k, Word g) {
    const Word n = k * p;
    const Word modulus = p * p;
    const Word step1 = power(g, n - 1, modulus);
    const Word step2 = power(g, n - 2, p);
    Word r = 1, a = 1, h1 = 1, h2 = 1, sum1 = 0, sum2 = 0;
    for (Word j = 1; j < p; ++j) {
        const Word q = g * a / p;
        r = g * r % modulus;
        a = r % p;
        const Word c = r / p;
        h1 = multiply(h1, step1, modulus);
        h2 = h2 * step2 % p;
        sum1 = (sum1 + q * h1) % modulus;
        const Word twice_correction = q * ((2 * c + p - q) % p) % p;
        sum2 = (sum2 + twice_correction * h2) % p;
    }
    const Word numerator = (sum1 + p * (sum2 * ((p + 1) / 2) % p)) % modulus;
    const Word denominator = (power(g, n, modulus) + modulus - 1) % modulus;
    return multiply(numerator, power(denominator, p * (p - 1) - 1, modulus),
                    modulus);
}

int main() {
    Word p, k, last_p = 0, g = 0;
    while (std::cin >> p >> k) {
        if (p < 5 || p > 1'000'000 || k < 4 || k > p - 3 || k % 2 != 0) {
            throw std::runtime_error("Pair outside supported range");
        }
        if (p != last_p) {
            g = primitive_root(p);
            last_p = p;
        }
        std::cout << p << ' ' << k << ' ' << depth(p, k, g) << '\n';
    }
    if (!std::cin.eof()) throw std::runtime_error("Invalid pair input");
}
