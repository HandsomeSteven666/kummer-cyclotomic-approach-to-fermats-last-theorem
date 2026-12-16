// Directly compute the half power-sum of exponent k*p-1 modulo p^2.
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;

Word product(Word a, Word b, Word modulus) {
    return static_cast<Word>(Wide(a)*b % modulus);
}

Word power(Word a, Word exponent, Word modulus) {
    Word result = 1;
    for (; exponent; exponent /= 2) {
        if (exponent % 2) result = product(result, a, modulus);
        a = product(a, a, modulus);
    }
    return result;
}

std::vector<Word> prime_divisors(Word n) {
    std::vector<Word> factors;
    for (Word d = 2; d <= n/d; ++d) {
        if (n % d) continue;
        factors.push_back(d);
        do { n /= d; } while (n % d == 0);
    }
    if (n > 1) factors.push_back(n);
    return factors;
}

struct Block {
    Word signed_powers, correction, carry;
};

struct Step {
    Word multiplier, square_multiplier, even_multiplier;
    std::vector<Block> blocks;
};

Step prepare(unsigned width, Word p, Word exponent) {
    const Word square = p*p, a = power(2, exponent, square), b = power(2, exponent-1, p);
    const Word words = Word(1) << width;
    Step step{words, power(a, width, square), power(b, width, p), {}};
    step.blocks.reserve(words);
    for (Word bits = 0; bits < words; ++bits) {
        Word odd_power = 1, even_power = 1, carry = 0, signed_powers = 0, correction = 0;
        for (unsigned j = width; j > 0; --j) {
            bool upper = (bits >> (j-1)) & 1;
            signed_powers = (signed_powers + (upper ? square-odd_power : odd_power)) % square;
            correction = (correction + (upper ? 2*p-carry-even_power : carry)) % p;
            odd_power = product(odd_power, a, square);
            even_power = even_power*b % p;
            carry = (carry*(a % p) + (upper ? even_power : 0)) % p;
        }
        step.blocks.push_back({signed_powers, correction, carry});
    }
    return step;
}

struct Powers {
    Word residue, odd, even;
};

Word accumulate(const Step& step, Word p, Powers& state) {
    const Word square = p*p;
    const Word shifted = state.residue*step.multiplier;
    const Block& block = step.blocks[shifted/p];
    const Word contribution = (product(block.signed_powers, state.odd, square)
                             + p*(block.correction*state.even % p)) % square;
    state.odd = (product(step.square_multiplier, state.odd, square)
               + p*(block.carry*state.even % p)) % square;
    state.even = state.even*step.even_multiplier % p;
    state.residue = shifted % p;
    return contribution;
}

void certificate(Word p, Word k, unsigned width) {
    if (p < 5 || p > std::numeric_limits<Word>::max()/2/p || k < 4 || k > p-3 ||
        k % 2 || width == 0 || width > 16 || prime_divisors(p) != std::vector<Word>{p})
        throw std::runtime_error("Expected prime p, even k, and bit width from 1 to 16");
    Word order = p-1, g = 2;
    const auto factors = prime_divisors(p-1);
    for (auto l : factors)
        while (order % l == 0 && power(2, order/l, p) == 1) order /= l;
    for (;; ++g) {
        bool primitive = true;
        for (auto l : factors) if (power(g, (p-1)/l, p) == 1) primitive = false;
        if (primitive) break;
    }
    const Word length = order % 2 ? order : order/2, cosets = (p-1)/(2*length);
    const Word exponent = k*p-1, square = p*p;
    const Step step = prepare(width, p, exponent), tail = prepare(length % width, p, exponent);
    Word seed = 1, sum = 0;
    for (Word j = 0; j < cosets; ++j) {
        Powers state{seed, power(seed, exponent, square), power(seed, exponent-1, p)};
        Word local_sum = 0;
        for (Word i = 0; i < length/width; ++i)
            local_sum = (local_sum + accumulate(step, p, state)) % square;
        local_sum = (local_sum + accumulate(tail, p, state)) % square;
        if (state.residue != (order % 2 ? seed : p-seed) ||
            state.odd != power(state.residue, exponent, square) ||
            state.even != power(state.residue, exponent-1, p))
            throw std::runtime_error("Orbit endpoint mismatch");
        sum = (sum + local_sum) % square;
        std::cout << "coset " << j << " seed " << seed << " sum " << local_sum << '\n';
        seed = seed*g % p;
    }
    const Word factor = 2*((power(2, p-1-k, p)+p-1) % p) % p;
    if (!factor || sum % p) throw std::runtime_error("Expected nonsingular irregular pair");
    std::cout << "p " << p << " k " << k << " order " << order << " length " << length
              << " sum " << sum << " sum/p " << sum/p << " factor " << factor
              << " digit " << sum/p*power(factor, p-2, p)%p << std::endl;
}

int main() {
    Word p, k;
    unsigned width;
    while (std::cin >> p >> k >> width) certificate(p, k, width);
    if (!std::cin.eof()) throw std::runtime_error("Expected p k width");
}
