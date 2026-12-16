// Compute the second-case depth digit using two Bernoulli half-sums.
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;

Word multiply(Word a, Word b, Word modulus) {
    return static_cast<Word>(Wide(a)*b % modulus);
}

Word power(Word a, Word n, Word modulus) {
    Word result = 1;
    while (n) {
        if (n % 2) result = multiply(result, a, modulus);
        a = multiply(a, a, modulus);
        n /= 2;
    }
    return result;
}

Word primitive_root(Word p) {
    std::vector<Word> factors;
    Word remaining = p-1;
    for (Word d = 2; d*d <= remaining; ++d) {
        if (remaining % d) continue;
        factors.push_back(d);
        do { remaining /= d; } while (remaining % d == 0);
    }
    if (remaining > 1) factors.push_back(remaining);
    for (Word g = 2; g < p; ++g) {
        bool primitive = true;
        for (Word d : factors) {
            if (power(g, (p-1)/d, p) == 1) {
                primitive = false;
                break;
            }
        }
        if (primitive) return g;
    }
    throw std::runtime_error("No primitive root");
}

struct Digit {
    Word first_half_sum, second_half_sum, depth;
};

Digit digit(Word p, Word k, Word g) {
    const Word half = (p-1)/2;
    const Word modulus = p*p;
    const Word step0 = power(g, k-1, modulus);
    const Word step1 = power(g, k+p-2, modulus);
    const Word step_even = power(g, k-2, p);
    const Word factor0 = k-1;
    const Word factor1 = k-2;
    Word r = 1, b0 = 1, b1 = 1, even = 1, sum0 = 0, sum1 = 0;
    for (Word j = 0; j < half; ++j) {
        const bool negate = r % p > half;
        const Word lift = negate ? modulus-r : r;
        const Word correction = (lift/p)*even % p;
        const Word v0 = negate ? modulus-b0 : b0;
        const Word v1 = negate ? modulus-b1 : b1;
        sum0 = (sum0+v0+modulus-p*(factor0*correction % p)) % modulus;
        sum1 = (sum1+v1+modulus-p*(factor1*correction % p)) % modulus;
        r = multiply(r, g, modulus);
        b0 = multiply(b0, step0, modulus);
        b1 = multiply(b1, step1, modulus);
        even = even*step_even % p;
    }
    if (sum0 % p || sum1 % p) throw std::runtime_error("Not an irregular pair");
    const Word factor = 2*((power(2, p-1-k, p)+p-1) % p) % p;
    if (!factor) throw std::runtime_error("Singular half-sum factor");
    const Word linear = ((p+1-k)*(sum0/p)+k*(sum1/p)) % p;
    return {sum0/p, sum1/p, linear*power(factor, p-2, p) % p};
}

int main(int argc, char** argv) {
    const bool show_sums = argc == 2 && std::string_view(argv[1]) == "--half-sums";
    if (argc != 1 && !show_sums) throw std::runtime_error("Expected no argument or --half-sums");
    Word p, k, last_p = 0, g = 0;
    while (std::cin >> p >> k) {
        if (p < 5 || p > std::numeric_limits<Word>::max()/3/p || k < 4 || k > p-3 || k % 2) {
            throw std::runtime_error("Pair outside supported range");
        }
        if (p != last_p) {
            g = primitive_root(p);
            last_p = p;
        }
        const auto result = digit(p, k, g);
        std::cout << p << ' ' << k << ' ' << result.depth;
        if (show_sums) std::cout << ' ' << result.first_half_sum << ' ' << result.second_half_sum;
        std::cout << std::endl;
    }
    if (!std::cin.eof()) throw std::runtime_error("Invalid pair input");
}
