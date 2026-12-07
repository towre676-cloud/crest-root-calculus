// Signed counts of Q(x,y,z)=m^2 for a batch of reduced positive ternary Grams.
// Input order: D a b c u v w B. Output: one row of B counts per input.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using integer = std::int64_t;

integer isqrt(integer n) {
    if (n < 0) throw std::domain_error("negative radicand");
    integer r = static_cast<integer>(std::sqrt(static_cast<double>(n)));
    while ((r + 1) * (r + 1) <= n) ++r;
    while (r * r > n) --r;
    return r;
}

integer floor_div(integer n, integer d) {
    return n / d - (n % d < 0);
}

struct Form {
    integer det, a, b, c, u, v, w, bound;
};

std::vector<integer> square_counts(const Form& form) {
    const auto [det, a, b, c, u, v, w, bound] = form;
    // Inputs are the reduced neighbours produced by the bounded census.
    // These entry bounds also keep intermediate signed products in range.
    if (a < 1 || a > 1000 || b < 1 || b > 10000 || c < 1 || c > 1000000 ||
        u < -1000 || u > 1000 || v < -1000 || v > 1000 || w < -10000 || w > 10000 ||
        det < 1 || det > 1000000 || bound < 1 || bound > 8192)
        throw std::domain_error("form outside the supported census range");
    const integer h = a*b - u*u, k = a*w - u*v;
    if (h <= 0 || det != h*c + 2*u*v*w - a*w*w - b*v*v)
        throw std::domain_error("invalid positive Gram or determinant");

    const integer cap = bound*bound;
    const integer zmax = isqrt(h*cap / det);
    const integer gap = std::gcd(a, std::gcd(u, v));
    std::vector<integer> counts(bound+1);
    std::vector<std::uint32_t> binary_counts(cap+a+1);
    for (integer r = 0; 2*r <= a; r += gap) {
        std::fill(binary_counts.begin(), binary_counts.end(), 0);
        // F(y,z)=h*y^2+2*k*y*z+f*z^2. Its bound is a*cap.
        for (integer z = -zmax; z <= zmax; ++z) {
            const integer radius = isqrt(a*(h*cap - det*z*z));
            const integer ymin = -floor_div(radius+k*z, h);
            const integer ymax = floor_div(radius-k*z, h);
            for (integer y = ymin; y <= ymax; ++y) {
                if ((u*y + v*z - r) % a) continue;
                // h*F=(h*y+k*z)^2+a*det*z^2. The direct expression
                // can have large cancelling terms on very skew forms.
                const integer shifted_y = h*y+k*z;
                const integer binary = (shifted_y*shifted_y + a*det*z*z) / h;
                ++binary_counts[(binary + r*r) / a];
            }
        }
        // X=a*x+u*y+v*z. For X=a*j+r, a*m^2-X^2=F(y,z).
        // Negating all three variables identifies opposite residue classes.
        const int multiplicity = (r == 0 || 2*r == a) ? 1 : 2;
        for (integer m = 1; m <= bound; ++m) {
            const integer square = m*m, radius = isqrt(a*square);
            const integer jmin = -floor_div(radius+r, a);
            const integer jmax = floor_div(radius-r, a);
            integer total = 0;
            for (integer j = jmin; j <= jmax; ++j)
                total += binary_counts[square - a*j*j - 2*j*r];
            counts[m] += multiplicity*total;
        }
    }
    return counts;
}

int main(int argc, char** argv) {
    if (argc != 3 || std::string(argv[2]) != "--theta") {
        std::cerr << "usage: square_shells MAX_DEGREE --theta\n";
        return 2;
    }
    const int limit = std::stoi(argv[1]);
    Form form;
    while (std::cin >> form.det) {
        if (!(std::cin >> form.a >> form.b >> form.c >> form.u >> form.v >> form.w >> form.bound)
            || form.bound > limit) return 2;
        const auto counts = square_counts(form);
        for (integer m = 1; m <= form.bound; ++m) std::cout << counts[m] << ' ';
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 2;
}
