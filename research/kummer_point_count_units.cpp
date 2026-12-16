#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using Word = std::uint64_t;
using Wide = __uint128_t;

Word power_mod(Word base, Word exponent, Word modulus) {
    Word result = 1;
    while (exponent != 0) {
        if (exponent & 1) result = result * base % modulus;
        base = base * base % modulus;
        exponent >>= 1;
    }
    return result;
}

class Montgomery {
public:
    explicit Montgomery(Word modulus) : modulus_(modulus) {
        Word inverse = 1;
        for (int step = 0; step < 6; ++step) inverse *= 2 - modulus_ * inverse;
        negative_inverse_ = 0 - inverse;
        one_ = static_cast<Word>((Wide(1) << 64) % modulus_);
    }

    Word one() const { return one_; }
    Word encode(Word value) const { return static_cast<Word>(Wide(value) * one_ % modulus_); }

    Word multiply(Word left, Word right) const {
        const Wide product = Wide(left) * right;
        const Word adjust = static_cast<Word>(product) * negative_inverse_;
        const Word reduced = static_cast<Word>((product + Wide(adjust) * modulus_) >> 64);
        return reduced >= modulus_ ? reduced - modulus_ : reduced;
    }

    Word subtract(Word left, Word right) const {
        return left >= right ? left - right : modulus_ - (right - left);
    }

    Word raised(Word base, Word exponent) const {
        Word result = one_;
        while (exponent != 0) {
            if (exponent & 1) result = multiply(result, base);
            base = multiply(base, base);
            exponent >>= 1;
        }
        return result;
    }

private:
    Word modulus_;
    Word negative_inverse_;
    Word one_;
};

Word digit_product(const Montgomery& ring, const std::vector<Word>& buckets) {
    Word running = ring.one();
    Word product = ring.one();
    for (std::size_t i = buckets.size() - 1; i != 0; --i) {
        running = ring.multiply(running, buckets[i]);
        product = ring.multiply(product, running);
    }
    return product;
}

int main() {
    Word p, ell, xi, weight, generator, start, stop;
    unsigned width;
    if (!(std::cin >> p >> ell >> xi >> weight >> generator >> start >> stop >> width)
        || p < 5 || p >= (Word(1) << 31) || ell <= p || ell >= (Word(1) << 62)
        || ell % 2 == 0 || xi <= 1 || xi >= ell || weight < 2 || weight > p - 3
        || weight % 2 != 0 || generator <= 1 || generator >= p
        || start > stop || stop > (p - 1) / 2 || width == 0 || width > 16
        || p > (Word(1) << (2 * width))) return 2;

    const Montgomery ring(ell);
    const Word radix = Word(1) << width;
    const Word low_mask = radix - 1;
    const Word root = ring.encode(xi);
    const Word giant_root = ring.raised(root, radix);
    std::vector<Word> small(radix, ring.one());
    std::vector<Word> giant((p - 1) / radix + 1, ring.one());
    for (Word j = 1; j < small.size(); ++j) small[j] = ring.multiply(small[j - 1], root);
    for (Word j = 1; j < giant.size(); ++j) giant[j] = ring.multiply(giant[j - 1], giant_root);

    std::array<std::vector<Word>, 2> buckets{
        std::vector<Word>(radix, ring.one()), std::vector<Word>(radix, ring.one())
    };
    const Word twice_one = ring.encode(2);
    const Word weight_step = power_mod(generator, p - 1 - weight, p);
    Word i = power_mod(generator, start, p);
    Word coefficient = power_mod(weight_step, start, p);
    for (Word j = start; j < stop; ++j) {
        const Word positive = ring.multiply(giant[i >> width], small[i & low_mask]);
        const Word inverse_index = p - i;
        const Word negative = ring.multiply(giant[inverse_index >> width],
                                            small[inverse_index & low_mask]);
        const Word factor = ring.subtract(ring.subtract(twice_one, positive), negative);
        const Word low = coefficient & low_mask;
        const Word high = coefficient >> width;
        buckets[0][low] = ring.multiply(buckets[0][low], factor);
        buckets[1][high] = ring.multiply(buckets[1][high], factor);
        i = i * generator % p;
        coefficient = coefficient * weight_step % p;
    }

    const Word low_product = digit_product(ring, buckets[0]);
    const Word high_product = digit_product(ring, buckets[1]);
    const Word product = ring.multiply(low_product, ring.raised(high_product, radix));
    std::cout << ring.multiply(product, 1) << '\n';
}
