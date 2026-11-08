// Exhaust synthetic cross coefficients for a fixed five-label profile over F_37.
#include <array>
#include <cassert>
#include <iostream>
#include <vector>

constexpr int p = 37;
using Vector = std::array<int, 5>;
using Matrix = std::array<Vector, 5>;
using Weights = std::array<int, 9>;
using Coefficients = std::array<int, 5>;
constexpr Weights labels{10, 4, 24, 6, 22, 28, 12, 8, 28};

int mod(int n) {
    const int remainder = n % p;
    return remainder < 0 ? remainder + p : remainder;
}

int power(int a, int n) {
    int result = 1;
    a = mod(a);
    while (n > 0) {
        if (n % 2) result = mod(result*a);
        a = mod(a*a);
        n /= 2;
    }
    return result;
}

Matrix matrix(const Coefficients& coefficients, const Weights& e) {
    const auto [beta, ac, ad, bc, bd] = coefficients;
    const auto [k, a, b, c, d, L, R, S, N] = e;
    return {{
        {0, b, -a, beta*d, -beta*c},
        {-b, 0, k, ac*L, ad*R},
        {a, -k, 0, bc*S, bd*N},
        {-beta*d, -ac*L, -bc*S, 0, beta*k},
        {beta*c, -ad*R, -bd*N, -beta*k, 0}
    }};
}

Vector multiply(const Matrix& matrix, const Vector& vector) {
    Vector result{};
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; j < 5; ++j) result[i] += matrix[i][j]*vector[j];
        result[i] = mod(result[i]);
    }
    return result;
}

Vector cofactor(const Matrix& m) {
    Vector result{};
    for (int i = 0; i < 5; ++i) {
        std::array<int, 4> indices{};
        int next = 0;
        for (int j = 0; j < 5; ++j)
            if (j != i) indices[next++] = j;
        const auto [a,b,c,d] = indices;
        const int pf = m[a][b]*m[c][d] - m[a][c]*m[b][d] + m[a][d]*m[b][c];
        result[i] = mod(i%2 ? -pf : pf);
    }
    return result;
}

struct Ratio {
    Weights odd{}, affine{};
    Vector inverse{};
    bool invertible = true;

    explicit Ratio(int t) {
        for (int i = 0; i < 9; ++i) {
            const int l = labels[i];
            odd[i] = mod(power(t-1,l) - power(t+1,l));
            affine[i] = mod(power(t-1,l) - 1 - power(t,l));
            if (i < 5) {
                const int factor = mod(1-power(t,l));
                invertible = invertible && factor != 0;
                inverse[i] = power(factor,p-2);
            }
        }
    }
};

bool zero(const Vector& v) {
    for (int entry : v) if (entry != 0) return false;
    return true;
}

bool excludes(const Coefficients& coefficients, const Ratio& ratio) {
    const auto odd_matrix = matrix(coefficients, ratio.odd);
    const auto v = cofactor(odd_matrix);
    if (zero(v)) return false;
    assert(zero(multiply(odd_matrix, v)));
    Weights mean{};
    for (int i = 0; i < 5; ++i) mean[i] = mod(v[i]*ratio.inverse[i]);
    const auto direction = multiply(matrix(coefficients, mean), v);
    const auto target = multiply(matrix(coefficients, ratio.affine), v);
    if (zero(direction)) return !zero(target);
    for (int i = 0; i < 5; ++i)
        for (int j = i+1; j < 5; ++j)
            if (mod(direction[i]*target[j] - direction[j]*target[i])) return true;
    return false;
}

int main(int argc, char**) {
    const Ratio first(2);
    assert(first.invertible);
    std::vector<Coefficients> remainder;
    long long total = 0;
    for (int beta = 1; beta < p; ++beta)
        for (int ac = 0; ac < p; ++ac)
            for (int ad = 0; ad < p; ++ad)
                for (int bc = 0; bc < p; ++bc)
                    for (int bd = 0; bd < p; ++bd) {
                        const Coefficients values{beta, ac, ad, bc, bd};
                        ++total;
                        if (!excludes(values, first)) remainder.push_back(values);
                    }
    std::cout << "total " << total << '\n';
    std::cout << "ratio 2 remaining " << remainder.size() << '\n';
    if (argc > 1) {
        for (const auto& values : remainder) {
            std::cout << "stage2";
            for (int value : values) std::cout << ' ' << value;
            std::cout << '\n';
        }
    }
    for (int t = 3; t <= p/2 && !remainder.empty(); ++t) {
        const Ratio ratio(t);
        if (!ratio.invertible) continue;
        std::vector<Coefficients> next;
        for (const auto& values : remainder)
            if (!excludes(values, ratio)) next.push_back(values);
        remainder.swap(next);
        std::cout << "ratio " << t << " remaining " << remainder.size() << '\n';
    }
    for (const auto& values : remainder) {
        std::cout << "candidate";
        for (int value : values) std::cout << ' ' << value;
        std::cout << '\n';
    }
}
