// Batch depth digits using one half-sum and its Fermat-quotient correction.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main sparse_example_main
#include "second_case_depth_sparse.cpp"
#undef main
#pragma GCC diagnostic pop

#include <limits>
#include <string_view>

class Montgomery {
public:
    explicit Montgomery(Word modulus) : modulus_(modulus) {
        Word inverse = 1;
        for (int i = 0; i < 6; ++i) inverse *= 2-modulus_*inverse;
        negative_inverse_ = 0-inverse;
        one_ = static_cast<Word>((Wide(1) << 64) % modulus_);
    }

    Word encode(Word value) const { return multiply(value, one_, modulus_); }
    Word one() const { return one_; }

    Word product(Word a, Word b) const {
        const Wide t = Wide(a)*b;
        const Word correction = static_cast<Word>(t)*negative_inverse_;
        const Word value = static_cast<Word>((t+Wide(correction)*modulus_) >> 64);
        return value >= modulus_ ? value-modulus_ : value;
    }

private:
    Word modulus_;
    Word negative_inverse_;
    Word one_;
};

Word add_mod(Word left, Word right, Word modulus) {
    const Word sum = left+right;
    return sum >= modulus ? sum-modulus : sum;
}

struct Channel {
    Word k, step, even_step, value, even, half_sum = 0, slope = 0;
};

std::vector<Word> depth_digits(Word p, const std::vector<Word>& indices, Word g) {
    const Word half = (p-1)/2;
    const Word modulus = p*p;
    const Montgomery ring(modulus);
    const Word scale_mod_p = ring.one() % p;
    const Word qg = (power(g, p-1, modulus)-1)/p;
    std::vector<Channel> channels;
    for (Word k : indices) {
        channels.push_back({k, ring.encode(power(g, k-1, modulus)), power(g, k-2, p),
                            ring.one(), scale_mod_p});
    }

    Word lift = 1, qj = 0;
    for (Word j = 0; j < half; ++j) {
        const Word a = lift % p;
        const Word high = lift/p;
        const bool negate = a > half;
        const Word b = negate ? p-a : a;
        const Word c = negate ? p-1-high : high;
        const Word quotient_factor = (b*qj+c) % p;
        for (auto& channel : channels) {
            const Word signed_value = negate ? modulus-channel.value : channel.value;
            const Word correction = p*((channel.k-1)*c % p*channel.even % p);
            channel.half_sum = add_mod(channel.half_sum, signed_value, modulus);
            channel.half_sum = add_mod(channel.half_sum,
                                       correction ? modulus-correction : 0, modulus);
            channel.slope = add_mod(channel.slope, channel.even*quotient_factor % p, p);
            channel.value = ring.product(channel.value, channel.step);
            channel.even = channel.even*channel.even_step % p;
        }
        lift = multiply(lift, g, modulus);
        qj = add_mod(qj, qg, p);
    }

    const Word inverse_scale = power(scale_mod_p, p-2, p);
    std::vector<Word> results;
    for (const auto& channel : channels) {
        const Word half_sum = ring.product(channel.half_sum, 1);
        if (half_sum % p) throw std::runtime_error("Not an irregular pair");
        const Word slope = channel.slope*inverse_scale % p;
        const Word factor = 2*((power(2, p-1-channel.k, p)+p-1) % p) % p;
        if (!factor) throw std::runtime_error("Singular half-sum factor");
        const Word combined = (half_sum/p+channel.k*slope) % p;
        results.push_back(combined*power(factor, p-2, p) % p);
    }
    return results;
}

void report(Word p, const std::vector<Word>& indices, bool carry) {
    if (indices.empty()) return;
    const Word g = primitive_root(p);
    if (!carry) {
        const auto digits = depth_digits(p, indices, g);
        for (std::size_t i = 0; i < indices.size(); ++i) {
            std::cout << p << ' ' << indices[i] << ' ' << digits[i] << '\n';
        }
        return;
    }
    if (g >= std::numeric_limits<Word>::max()/(p*p)) {
        throw std::runtime_error("Primitive root exceeds the carry kernel range");
    }
    for (Word k : indices) {
        const Word residue = depth(p, k, g);
        if (residue % p) throw std::runtime_error("Not an irregular pair");
        std::cout << p << ' ' << k << ' ' << residue/p << '\n';
    }
}

int main(int argc, char** argv) {
    const bool carry = argc == 2 && std::string_view(argv[1]) == "--carry";
    if (argc != 1 && !carry) throw std::runtime_error("Expected no argument or --carry");
    Word p = 0, k = 0, active = 0;
    std::vector<Word> indices;
    while (std::cin >> p >> k) {
        if (p < 5 || p >= (Word(1) << 31) || k < 4 || k > p-3 || k % 2) {
            throw std::runtime_error("Pair outside supported range");
        }
        if (p != active) {
            report(active, indices, carry);
            indices.clear();
            active = p;
        }
        indices.push_back(k);
    }
    if (!std::cin.eof()) throw std::runtime_error("Invalid pair input");
    report(active, indices, carry);
}
