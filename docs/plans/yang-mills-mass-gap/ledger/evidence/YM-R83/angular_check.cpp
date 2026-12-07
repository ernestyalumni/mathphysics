// Independent floating-point check of the certified SU(2) singlet projection.
// Direct angular integration of the determinant with separately computed weights.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

struct Values {
    long double singlet, all_colors;
};

Values trace(int L, const std::string& shape, int h) {
    const long double pi = std::acos(-1.0L);
    int side[3]{}, lim[3]{};
    for (size_t i = 0; i < shape.size(); ++i) {
        side[i] = shape[i] - '0';
        lim[i] = L ? L * side[i] : 24;
    }
    std::map<long double, int> weights;
    for (int x = 0; x <= lim[0]; ++x) {
        for (int y = 0; y <= lim[1]; ++y) {
            for (int z = 0; z <= lim[2]; ++z) {
                int k[] = {x,y,z};
                int copies = (x>0)+(y>0)+(z>0)-1;
                if (copies < 1) continue;
                long double norm2=0;
                for (size_t i=0;i<shape.size();++i) {
                    long double a = L ? std::sin(pi*k[i]/(2*(L*side[i]+1))) : k[i]/(long double)side[i];
                    norm2+=a*a;
                }
                long double energy = L ? 2*L*std::asinh(std::sqrt(norm2)) : pi*std::sqrt(norm2);
                long double q = std::exp(-h*energy);
                if (q>1e-20L) weights[q]+=copies;
            }
        }
    }
    long double neutral_color = 0;
    for (auto [q,mult] : weights) neutral_color -= mult * std::log1p(-q);
    const int grid = 512;
    long double total=0;
    for (int j=0;j<grid;j++) {
        long double c=std::cos(pi*(j+0.5L)/grid), logdet=neutral_color;
        for (auto [q,mult] : weights) logdet -= mult * std::log1p(q*q-2*q*c);
        total += (1-c)*std::exp(logdet);
    }
    return {std::log(total/grid),3*neutral_color};
}
int main() {
    std::cout << std::setprecision(18);
    for(int l : {2,4,8,16,0}) for(std::string shape : {"11","21","22","111","211","221","222"}) {
        for(int h : {1,2,4}) {
            Values r=trace(l,shape,h);
            std::cout << l << ' ' << shape << ' ' << h << ' ' << r.singlet << ' ' << r.all_colors << '\n';
        }
        std::cout << std::flush;
    }
}
