// Reuse the independent carry formula after checking its 64-bit range.
#define main small_band_main
#include "second_case_depth_sparse.cpp"
#undef main

#include <limits>

int main() {
    Word p = 0, k = 0, last_p = 0, g = 0;
    while (std::cin >> p >> k) {
        if (p < 163577356 || p > 163578000 || k < 4 || k > p-3 || k % 2) {
            throw std::runtime_error("Pair outside the cross-check interval");
        }
        if (p != last_p) {
            g = primitive_root(p);
            last_p = p;
        }
        const Word modulus = p*p;
        // The original formula uses g*r and sum1+q*h1 without widening.
        if (g >= std::numeric_limits<Word>::max()/modulus) {
            throw std::runtime_error("Primitive root exceeds the carry kernel range");
        }
        const Word residue = depth(p, k, g);
        if (residue % p) throw std::runtime_error("Not an irregular pair");
        std::cout << p << ' ' << k << ' ' << residue/p << std::endl;
    }
    if (!std::cin.eof()) throw std::runtime_error("Invalid pair input");
}
