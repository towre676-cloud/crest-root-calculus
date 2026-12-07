// Read reduced parents from delay/parents.cpp. Keep candidates for equality
// of two unordered pairs among the four 3-neighbour isometry classes.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

using Point = std::array<int, 3>;
using i64 = long long;
constexpr int cap = 96;
constexpr int scaled_cap = 9 * cap;

int residue(int x) { return (x % 3 + 3) % 3; }
int code(const Point& p) { return 9*p[0] + 3*p[1] + p[2]; }

int radius(i64 cofactor, i64 determinant) {
    const i64 n = scaled_cap * cofactor / determinant;
    int r = static_cast<int>(std::sqrt(static_cast<double>(n)));
    while (i64(r+1)*(r+1) <= n) ++r;
    while (i64(r)*r > n) --r;
    return r;
}

int main() {
    int d,a,b,c,u,v,w;
    while (std::cin >> d >> a >> b >> c >> u >> v >> w) {
        auto q = [&](int x, int y, int z) -> i64 {
            return i64(a)*x*x + i64(b)*y*y + i64(c)*z*z
                 + 2*(i64(u)*x*y + i64(v)*x*z + i64(w)*y*z);
        };
        std::array<Point,4> normals{};
        std::array<int,27> directions{};
        std::array<std::array<int,cap+1>,4> counts{};
        directions.fill(-1);
        int seen = 0;
        for (int h = 0; h < 3; ++h)
        for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k) {
            if ((h ? h : j ? j : k) != 1 || q(h,j,k)%3) continue;
            if (seen == 4) throw std::runtime_error("singular conic");
            normals[seen] = {a*h+u*j+v*k, u*h+b*j+w*k, v*h+w*j+c*k};
            directions[code({h,j,k})] = directions[code({2*h%3,2*j%3,2*k%3})] = seen++;
        }
        if (seen != 4) throw std::runtime_error("four isotropic lines required");
        const int bx=radius(i64(b)*c-w*w,d), by=radius(i64(a)*c-v*v,d);
        const int bz=radius(i64(a)*b-u*u,d);
        for (int x = -bx; x <= bx; ++x)
        for (int y = -by; y <= by; ++y)
        for (int z = -bz; z <= bz; ++z) {
            const i64 n = q(x,y,z);
            if (n > scaled_cap || n%9) continue;
            const int direction = code({residue(x),residue(y),residue(z)});
            if (direction == 0) {
                // An integral vector (x,y,z)/3 belongs to N_l precisely
                // when its pairing with l is zero mod 3.
                for (int i=0; i<4; ++i) {
                    auto [h,j,k] = normals[i];
                    if ((h*i64(x)+j*i64(y)+k*i64(z)) % 9 == 0) ++counts[i][n/9];
                }
            } else if (directions[direction] != -1) {
                // A vector with nonzero residue on l belongs to N_l exactly
                // when its norm is integral (already checked by n % 9).
                ++counts[directions[direction]][n/9];
            }
        }
        int partitions = 0;
        for (int j=1; j<4; ++j) {
            int k=j%3+1, l=k%3+1;
            if ((counts[0]==counts[k] && counts[j]==counts[l]) ||
                (counts[0]==counts[l] && counts[j]==counts[k])) partitions |= 1<<(j-1);
        }
        if (partitions)
            std::cout << d << ' ' << a << ' ' << b << ' ' << c << ' '
                      << u << ' ' << v << ' ' << w << ' ' << partitions << '\n';
    }
}
