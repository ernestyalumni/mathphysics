// Deterministic numerical cross-check of the directional S^3 susceptibility.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
int main() {
    const int count = 2048;
    const long double pi = std::acos(-1.0L);
    std::vector<long double> y(count), side(count);
    for (int i=0; i<count; ++i) {
        const auto angle = (i+0.5L)*pi/count;
        y[i]=std::cos(angle);
        side[i]=std::sin(angle);
    }
    long double largest=0;
    for (int radius=0; radius<=36; ++radius) {
        for (int orientation=0; orientation<=32; ++orientation) {
            const auto r=1.02L*radius/36;
            const auto u=pi/2*orientation/32;
            const auto h=r*std::cos(u), s=r*std::sin(u);
            std::vector<long double> weight(count);
            long double sum=0, first=0;
            for (int i=0; i<count; ++i) {
                const auto z=s*side[i];
                const auto factor=(std::abs(z)<1e-12L)?1.0L:std::sinh(z)/z;
                weight[i]=side[i]*side[i]*std::exp(h*y[i])*factor;
                sum+=weight[i]; first+=weight[i]*y[i];
            }
            const auto mean=first/sum;
            long double mad=0;
            for (int i=0; i<count; ++i) mad+=weight[i]*std::abs(y[i]-mean)/sum;
            largest=std::max(largest,mad);
        }
    }
    std::printf("1,221 field directions/radii; largest sampled directional MAD %.12Lf; Haar %.12Lf\n",largest,4/(3*pi));
    return (std::abs(largest-4/(3*pi))<2e-7L)?0:1;
}
