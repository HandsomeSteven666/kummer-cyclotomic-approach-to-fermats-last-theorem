#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Digits = std::array<Word, 3>;

Word power(Word base, Word exponent, Word modulus) {
    Word value = 1;
    while (exponent) {
        if (exponent & 1) value = value*base % modulus;
        base = base*base % modulus;
        exponent >>= 1;
    }
    return value;
}

class Montgomery32 {
public:
    explicit Montgomery32(Word modulus) : modulus_(modulus), one_((Word(1) << 32) % modulus) {
        std::uint32_t inverse = 1;
        const auto odd = static_cast<std::uint32_t>(modulus);
        for (int i = 0; i < 5; ++i) inverse *= 2-odd*inverse;
        negative_inverse_ = 0-inverse;
    }

    Word one() const { return one_; }
    Word encode(Word value) const { return value*one_ % modulus_; }

    Word multiply(Word left, Word right) const {
        const Word value = left*right;
        const std::uint32_t adjust = static_cast<std::uint32_t>(value)*negative_inverse_;
        const Word residue = (value+Word(adjust)*modulus_) >> 32;
        return residue >= modulus_ ? residue-modulus_ : residue;
    }

    Word raised(Word base, Word exponent) const {
        Word value = one_;
        while (exponent) {
            if (exponent & 1) value = multiply(value, base);
            base = multiply(base, base);
            exponent >>= 1;
        }
        return value;
    }

private:
    Word modulus_, one_;
    std::uint32_t negative_inverse_;
};

void circular_chunk(Word p, Word k, Word ell, Word xi, Word g, Word start, Word stop) {
    constexpr Word block = Word(1) << 14;
    const Montgomery32 ring(ell);
    const Word root = ring.encode(xi);
    const Word high_step = ring.raised(root, block);
    std::vector<Word> low(block, ring.one()), high((p-1)/block+1, ring.one());
    for (Word j = 1; j < low.size(); ++j) low[j] = ring.multiply(low[j-1], root);
    for (Word j = 1; j < high.size(); ++j) high[j] = ring.multiply(high[j-1], high_step);

    const Word weight_step = power(g, p-1-k, p);
    Word i = power(g, start, p);
    Word weight = power(weight_step, start, p);
    Word product = ring.one(), weight_sum = 0, index_sum = 0;
    for (Word j = start; j < stop; ++j) {
        const Word xi_i = ring.multiply(high[i/block], low[i % block]);
        const Word base = (ring.one() >= xi_i ? ring.one() : ring.one()+ell)-xi_i;
        product = ring.multiply(product, ring.raised(base, weight));
        weight_sum = (weight_sum+weight) % p;
        index_sum = (index_sum+i*weight) % p;
        i = i*g % p;
        weight = weight*weight_step % p;
    }
    std::cout << ring.multiply(product, 1) << ' ' << weight_sum << ' ' << index_sum << '\n';
}

Digits multiply_digits(Digits left, Digits right, Word p) {
    const Word low = left[0]*right[0];
    const Word middle = left[0]*right[1]+left[1]*right[0]+low/p;
    const Word high = left[0]*right[2]+left[1]*right[1]+left[2]*right[0]+middle/p;
    return {low % p, middle % p, high % p};
}

void relative_chunk(Word p, Word g, Word start, Word stop, Digits step, Digits term) {
    Word a = power(g, start, p);
    Digits sum{0, 0, 0};
    for (Word j = start; j < stop; ++j) {
        const Word low = sum[0]+a*term[0];
        const Word middle = sum[1]+a*term[1]+low/p;
        const Word high = sum[2]+a*term[2]+middle/p;
        sum = {low % p, middle % p, high % p};
        term = multiply_digits(term, step, p);
        a = a*g % p;
    }
    std::cout << sum[0] << ' ' << sum[1] << ' ' << sum[2] << '\n';
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const std::string mode(argv[1]);
    Word p = 0, g = 0, start = 0, stop = 0;
    if (!(std::cin >> p >> g >> start >> stop) || p < 5 || p >= (Word(1) << 30)
        || g == 0 || g >= p || start > stop || stop >= p) return 2;
    if (mode == "circular") {
        Word k = 0, ell = 0, xi = 0;
        if (!(std::cin >> k >> ell >> xi) || k < 2 || k >= p-1
            || ell <= p || ell >= (Word(1) << 31) || ell % 2 == 0 || xi <= 1 || xi >= ell
            || stop > (p-1)/2) return 2;
        circular_chunk(p, k, ell, xi, g, start, stop);
    } else if (mode == "relative") {
        Digits step, initial;
        for (auto& value : step) if (!(std::cin >> value) || value >= p) return 2;
        for (auto& value : initial) if (!(std::cin >> value) || value >= p) return 2;
        relative_chunk(p, g, start, stop, step, initial);
    } else {
        return 2;
    }
}
