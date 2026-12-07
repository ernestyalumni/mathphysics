// Integer monotone Riemann sums after integrating one angle of A3 analytically.
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using u64=std::uint64_t;
using wide=unsigned __int128;
u64 root_floor(wide x) {
    u64 n=(u64)std::sqrt((long double)x);
    while(wide(n)*n>x) --n;
    while(wide(n+1)*(n+1)<=x) ++n;
    return n;
}
std::string decimal(wide n) {
    if(n<10) return std::to_string((unsigned)n);
    return decimal(n/10)+char('0'+n%10);
}
int main() {
    u64 N,Q;
    if(!(std::cin>>N>>Q) || N<2 || N>65536 || Q!=(u64(1)<<45)) return 2;
    std::vector<u64> lo(N+1),hi(N+1);
    for(u64 i=0;i<=N;++i) if(!(std::cin>>lo[i]>>hi[i]) || lo[i]>hi[i] || hi[i]>Q) return 3;
    const u64 F=100000000000ULL;
    const wide numer=wide(2)*Q*F;
    wide low=0,high=0;
    for(u64 j=0;j<=N;++j) for(u64 i=0;i<=j;++i) {
        const u64 mult=(j==i)?1:2;
        if(i && j) {
            u64 a=hi[i]+hi[j];
            u64 denom=root_floor(wide(a)*(a+Q))+1;
            low+=mult*(numer/denom);
        }
        if(j<N && (i || j)) {
            u64 a=lo[i]+lo[j];
            if(a==0) return 4;
            u64 denom=root_floor(wide(a)*(a+Q));
            high+=mult*((numer+denom-1)/denom);
        }
    }
    // On the cell containing the origin f(x,y)<=2/hypot(x,y), hence its
    // integral <= pi*sqrt(2)/N < 5/N. The other cells use their corners.
    high+=wide(5)*F*N;
    wide scale=wide(F)*N*N;
    std::cout<<N<<" lower "<<decimal(low)<<"/"<<decimal(scale)<<" upper "<<decimal(high)<<"/"<<decimal(scale)<<"\n";
}
