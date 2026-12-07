// Fixed-point positive cubature of the shifted SU(2) one-site Wilson action.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using I=std::int64_t;
using W=__int128_t;
using Row=std::array<I,5>;
using Sum=std::array<W,5>;
#ifndef YM_HAAR_BITS
#define YM_HAAR_BITS 44
#endif
#ifndef YM_HAAR_GRID_BITS
#define YM_HAAR_GRID_BITS 15
#endif
constexpr int value_bits=YM_HAAR_BITS, index_bits=value_bits-YM_HAAR_GRID_BITS;
constexpr I Q=I(1)<<value_bits, STEP=I(1)<<index_bits;
static_assert((W(-1)>>1)==-1,"requires an arithmetic signed right shift");
static I mul(I a,I b){
    // Floor of the exact signed 128-bit product, also for negative azimuths.
    return I((W(a)*b)>>value_bits);
}
struct Node { I v,w; };
struct Polar { I z,t,w; };
static void add(Sum &a,const Row &v,I w){
    for(int i=0;i<5;++i) a[i]+=W(v[i])*w;
}
static Row divide(const Sum &a,I den){
    Row out{};
    for(int i=0;i<5;++i) out[i]=I(a[i]/den);
    return out;
}
static I eval(const std::vector<I> &table,I u){
    if(u<=0) return table.front();
    size_t index=size_t(u>>index_bits);
    if(index>=table.size()-1) return table.back();
    return table[index]+I((W(table[index+1]-table[index])*(u&(STEP-1)))>>index_bits);
}
static I area(I d){
    d=std::max(-Q,std::min(Q,d));
    return Q-mul(d,d);
}
static I pair_area(const Polar &a,const Polar &b,I c){
    return area(mul(a.z,b.z)+mul(mul(a.t,b.t),c));
}
int main(int argc,char **argv){
    if(argc!=4) throw std::runtime_error("usage: finite_center case-directory first-tile stride");
    const std::string dir=argv[1];
    std::ifstream nodes(dir+"/nodes.txt");
    int degree,nb,db,nr,np,na;
    nodes>>degree>>nb>>db>>nr>>np>>na;
    if(!nodes||nb<0||db<=0||nr<=0||np<=0||na!=2*degree+1) throw std::runtime_error("bad nodes");
    const int first=std::stoi(argv[2]),stride=std::stoi(argv[3]);
    if(stride<1 || first<0) throw std::runtime_error("bad tile range");
    std::vector<Node> r(nr);
    std::vector<Polar> p(np);
    std::vector<I> ca(na);
    for(auto &a:r) nodes>>a.v>>a.w;
    for(auto &a:p) nodes>>a.z>>a.t>>a.w;
    for(auto &a:ca) nodes>>a;
    if(!nodes) throw std::runtime_error("truncated nodes");
    const I beta2=(2*Q*nb)/db;
    if(beta2*db!=2*Q*nb) throw std::runtime_error("use dyadic beta");
    const size_t count=1+(3*beta2)/STEP;
    std::vector<I> expval(count);
    std::ifstream bin(dir+"/exp.bin",std::ios::binary);
    bin.read(reinterpret_cast<char*>(expval.data()),count*sizeof(I));
    if(!bin||bin.peek()!=EOF||expval.front()!=Q) throw std::runtime_error("bad exp table");
    std::array<std::vector<I>,4> g;
    for(int s=0;s<4;++s){
        g[s].resize(count);
        for(size_t j=0;j<count;++j){
            W sum=0;
            for(auto a:r){
                const I u=beta2*s+mul(I(j)*STEP-beta2*s,a.v);
                sum+=W(eval(expval,u))*a.w;
            }
            g[s][j]=I(sum>>value_bits);
        }
    }
    for(int i=first;i<np;i+=stride){
        const std::string target=dir+"/tile-"+std::to_string(i)+".txt";
        if(std::ifstream(target)) continue;
        const auto start=std::chrono::steady_clock::now();
        const Polar &a=p[i];
        const I a12=area(a.z);
        Sum sum_z3{};
        for(auto b:p){
            const I a13=area(b.z);
            Sum sum_z4{};
            for(auto d:p){
                const I a14=area(d.z);
                Sum sum_alpha{};
                for(int alpha=0;alpha<=na/2;++alpha){
                    const I a23=pair_area(a,b,ca[alpha]);
                    Sum sum_gamma{};
                    for(int gamma=0;gamma<na;++gamma){
                        const I a24=pair_area(a,d,ca[gamma]);
                        const I a34=pair_area(b,d,ca[(alpha-gamma+na)%na]);
                        Sum sum_r1{};
                        for(auto r1:r){
                            const I x12=mul(r1.v,a12),x13=mul(r1.v,a13),x14=mul(r1.v,a14);
                            Sum sum_r2{};
                            for(auto r2:r){
                                const I m12=mul(x12,r2.v),x23=mul(r2.v,a23),x24=mul(r2.v,a24);
                                const I flux=x14+x24;
                                const I flip=x24-x14;
                                Sum sum_r3{};
                                for(auto r3:r){
                                    const I m13_23=mul(x13+x23,r3.v),q=mul(r3.v,a34);
                                    const I e=eval(expval,mul(beta2,m12+m13_23));
                                    const I e4=eval(expval,mul(beta2,Q-m12+m13_23));
                                    const Row val={
                                        mul(e,eval(g[0],mul(beta2,flux+q))),
                                        mul(e,eval(g[1],mul(beta2,Q+flip+q))),
                                        mul(e,eval(g[2],mul(beta2,2*Q-flux+q))),
                                        mul(e,eval(g[3],mul(beta2,3*Q-flux-q))),
                                        mul(e4,eval(g[1],mul(beta2,Q+flux-q)))};
                                    add(sum_r3,val,r3.w);
                                }
                                add(sum_r2,divide(sum_r3,Q),r2.w);
                            }
                            add(sum_r1,divide(sum_r2,Q),r1.w);
                        }
                        add(sum_gamma,divide(sum_r1,Q),1);
                    }
                    // Both azimuths are averaged together to retain precision.
                    for(int s=0;s<5;++s) sum_alpha[s]+=(alpha==0?1:2)*sum_gamma[s];
                }
                add(sum_z4,divide(sum_alpha,na*na),d.w);
            }
            add(sum_z3,divide(sum_z4,Q),b.w);
        }
        const Row result=divide(sum_z3,Q);
        const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::ofstream out(target+".partial");
        out<<i;
        for(auto v:result) out<<" "<<v;
        out<<"\n";out.close();
        if(!out||std::rename((target+".partial").c_str(),target.c_str())) throw std::runtime_error("tile write failed");
        std::cout<<"tile "<<i<<" seconds "<<seconds<<std::endl;
    }
}
