#pragma once
// Energy bins are exact. Scale estimates only seed integer square root corrections.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace rankheat {
using U = uint32_t;
using W = uint64_t;

#define REQUIRE(x) do {if(!(x)){std::fprintf(stderr,"%s:%d failed %s\n",__FILE__,__LINE__,#x);std::exit(2);}}while(false)

inline U power(U a, U n, U p) {
    W y=1;
    for(;n;n>>=1,a=W(a)*a%p) if(n&1)y=y*a%p;
    return static_cast<U>(y);
}

struct Parameters {
    U u, h, cutoff, len, channel, p, root;
    bool higher;
    std::string target;
    static constexpr U size = 1u<<18;
    Parameters(int argc, char** argv) {
        REQUIRE(argc==5);
        u=std::strtoul(argv[1],nullptr,10);
        REQUIRE(u==2 || u==4);
        h=u==2?2048:256;
        cutoff=u==2?64:384;
        len=h*cutoff;
        REQUIRE(2*len<=size);
        higher=std::string(argv[2])=="up";
        REQUIRE(higher || std::string(argv[2])=="down");
        channel=std::strtoul(argv[3],nullptr,10);
        REQUIRE(channel<(u==2?6u:18u));
        target=argv[4];
        // Descending primes p = 1 mod 2^18 between 2^29 and 2^30.
        U count=0;
        for(U k=4095;k>=2048;--k){
            p=k*size+1;
            bool ok=true;
            for(U d=3;W(d)*d<=p;d+=2)
                if(!(p%d)){ok=false;break;}
            if(ok && ++count==channel+1) break;
        }
        REQUIRE(count==channel+1 && p>(1u<<29) && p<(1u<<30));
        for(U a=2;a<p;++a){
            root=power(a,(p-1)/size,p);
            if(power(root,size/2,p)==p-1) break;
        }
        REQUIRE(power(root,size,p)==1 && power(root,size/2,p)==p-1);
    }
    void write(const std::vector<U>& coefficients) const {
        REQUIRE(coefficients.size()==len);
        U first=U(std::sqrt(2.0)*h)+(higher?1:0);
        REQUIRE(coefficients[0]==1 && coefficients[first]==0 && coefficients[2*first]==6);
        for(U t=1;t<2*first;++t) REQUIRE(coefficients[t]==0);
        for(U v:coefficients) REQUIRE(v<p);
        FILE *out=std::fopen(target.c_str(),"wb"); REQUIRE(out);
        const U header[]={0x35646d59,u,h,len,U(higher),channel,p,root};
        REQUIRE(std::fwrite(header,sizeof(U),8,out)==8);
        REQUIRE(std::fwrite(coefficients.data(),sizeof(U),len,out)==len);
        REQUIRE(!std::fclose(out));
    }
};
}
