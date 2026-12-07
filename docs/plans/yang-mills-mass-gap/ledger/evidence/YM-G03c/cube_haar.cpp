// Product-Haar integration for six normalized fundamental Wilson traces.
// Each cube edge occurs twice, so the four coordinate quaternions integrate
// every edge's homogeneous quadratic polynomial exactly.
#include <array>
#include <cassert>
#include <iostream>

using Face = std::array<int,4>;
using Faces = std::array<Face,6>;

int multiply(int q, int r) {
    const int a=q&3, b=r&3;
    static const bool neg[4][4] = {
        {false,false,false,false}, {false,true,false,true},
        {false,true,true,false}, {false,false,true,true}
    };
    return (q^r) ^ (neg[a][b] ? 4 : 0);
}

int inverse(int q) { return q ^ ((q&3) ? 4 : 0); }

Faces geometry() {
    int edge[8][3] = {};
    int next=0;
    for (int v=0;v<8;++v)
        for (int a=0;a<3;++a)
            if ((v & (1<<a))==0) edge[v][a]=next++;
    assert(next==12);
    Faces out;
    int face=0;
    for (int normal=0;normal<3;++normal) {
        int i=0;
        while(i==normal) ++i;
        int j=i+1;
        while(j==normal) ++j;
        for(int side=0;side<2;++side) {
            const int v=side<<normal;
            out[face++]={edge[v][i],edge[v|(1<<i)][j],edge[v|(1<<j)][i],edge[v][j]};
        }
    }
    return out;
}

int main() {
    const Faces faces=geometry();
    std::array<int,256> product;
    for(int c=0;c<256;++c) {
        int a=c&3,b=(c>>2)&3,d=(c>>4)&3,e=c>>6;
        product[c]=multiply(multiply(multiply(a,b),inverse(d)),inverse(e));
    }
    std::array<int,64> sums={};
    for(unsigned config=0;config<(1u<<24);++config) {
        int mask=0, sign=1;
        for(int p=0;p<6;++p) {
            const Face &f=faces[p];
            unsigned code=0;
            for(int i=0;i<4;++i)
                code |= ((config>>(2*f[i]))&3u)<<(2*i);
            const int q=product[code];
            if((q&3)>1) {sign=0; break;}
            if(q&4) sign=-sign;
            if(q&1) {mask|=1<<p; sign=-sign;} // tau(i*i) = -1
        }
        sums[mask]+=sign;
    }
    std::cout<<0<<' '<<sums[0]<<'\n';
    for(int i=0;i<6;++i) for(int j=i+1;j<6;++j) {
        int mask=(1<<i)|(1<<j);
        std::cout<<mask<<' '<<sums[mask]<<'\n';
    }
}
