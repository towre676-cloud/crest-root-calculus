// Fourier coefficients of y^2=x(x-74115)(x-3404715), exact integer arithmetic.
// Output one integer a_n per line for the Taylor and tail certificate.
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int limit = 500000;
constexpr std::int64_t r = 74115, s = 3404715;

int residue(std::int64_t x, int p) {
    const int v = static_cast<int>(x % p);
    return v < 0 ? v + p : v;
}
int plus_mod(int a, int b, int p) {
    const int sum = a + b;
    return sum >= p ? sum - p : sum;
}

int trace(int p) {
    if (p == 2) return 0; // additive; see proof
    std::vector<signed char> chi(p, -1);
    chi[0] = 0;
    for (int j = 1; j <= p/2; ++j)
        chi[std::int64_t(j)*j % p] = 1;
    // Three successive forward differences of x(x-r)(x-s) at 0.
    int value = 0, first = residue((1-r)*(1-s), p);
    int second = residue(6-2*(r+s), p), third = 6 % p;
    int result = 0;
    for (int x = 0; x < p; ++x) {
        result -= chi[value];
        value = plus_mod(value, first, p);
        first = plus_mod(first, second, p);
        second = plus_mod(second, third, p);
    }
    return result;
}

int main() {
    std::vector<int> smallest(limit+1), coefficients(limit+1);
    coefficients[1] = 1;
    for (int n = 2; n <= limit; ++n) {
        if (smallest[n] == 0) {
            coefficients[n] = trace(n);
            for (int j = n; j <= limit; j += n)
                if (smallest[j] == 0) smallest[j] = n;
        } else {
            const int p = smallest[n], m = n / p;
            int a = coefficients[p] * coefficients[m];
            const bool good = p != 2 && r % p && s % p && (s-r) % p;
            if (m % p == 0 && good) a -= p * coefficients[m/p];
            coefficients[n] = a;
        }
    }
    for (int n = 1; n <= limit; ++n) std::cout << coefficients[n] << '\n';
}
