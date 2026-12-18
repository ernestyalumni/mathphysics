#include <array>
#include <bit>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using Mask = uint64_t;
using Lift = std::array<int,4>;
constexpr Mask bit(int e) { return Mask{1} << e; }
constexpr Mask all = ~Mask{0};
std::array<Mask,64> partner{}, double_partner{};
std::array<std::bitset<96>,64> covered{};
std::array<std::array<int,4>,96> faces{};
Mask first=0, second=0;
int count(Mask m) { return std::popcount(m); }
int take(Mask& m) { int e=std::countr_zero(m); m &= m-1; return e; }
int weighted(int e, Mask m) {
    return count(partner[e]&m)+count(double_partner[e]&m);
}

void geometry() {
    int f=0;
    for(int x=0;x<16;++x)
        for(int a=0;a<4;++a)
            for(int b=a+1;b<4;++b) {
                faces[f]={4*x+a,4*(x^(1<<a))+b,4*(x^(1<<b))+a,4*x+b};
                for(int e:faces[f]) {
                    covered[e].set(f);
                    for(int k:faces[f]) if(k!=e) {
                        if(partner[e]&bit(k)) {
                            assert(!(double_partner[e]&bit(k)));
                            double_partner[e]|=bit(k);
                        }
                        partner[e]|=bit(k);
                    }
                }
                ++f;
            }
    assert(f==96);
    for(int e=0;e<64;++e) {
        assert(covered[e].count()==6 && weighted(e,all)==18);
        for(int k=0;k<64;++k) assert(weighted(e,bit(k))==weighted(k,bit(e)));
    }
    for(int a=0;a<4;++a) {
        first|=bit(a);
        second|=bit(4*(1<<a)+a);
    }
}

bool forest(Mask fixed, bool wider) {
    // Each quotient edge carries the displacement +unit(axis).
    // Traverse each component; count edges once and test all lift discrepancies.
    std::array<bool,16> seen{};
    std::array<Lift,16> lift{};
    for(int root=0;root<16;++root) if(!seen[root]) {
        std::array<int,16> queue{};
        int size=1, incidences=0;
        bool winding=false, coarse=false;
        queue[0]=root; seen[root]=true;
        for(int i=0;i<size;++i) {
            int v=queue[i];
            if(v==0) coarse=true;
            for(int a=0;a<4;++a) for(int s:{1,-1}) {
                int w=v^(1<<a), e=4*(s==1?v:w)+a;
                if(!(fixed&bit(e))) continue;
                ++incidences;
                Lift destination=lift[v];
                destination[a]+=s;
                if(!seen[w]) {
                    lift[w]=destination; seen[w]=true; queue[size++]=w;
                } else if(destination!=lift[w]) winding=true;
            }
        }
        int cycles=incidences/2-size+1;
        if(cycles>0 && (!wider || cycles>1 || !winding || coarse)) return false;
    }
    return true;
}

long covers_count=0, compatible_count=0;
void covers(std::bitset<96> used,Mask fixed) {
    if(used.all()) {
        ++covers_count;
        bool compatible=true;
        for(int a=0;a<4;++a)
            if(count(fixed&(bit(a)|bit(4*(1<<a)+a)))!=1) compatible=false;
        if(compatible) ++compatible_count;
        return;
    }
    int best=5; std::vector<int> choices;
    for(int f=0;f<96;++f) if(!used[f]) {
        std::vector<int> local;
        for(int e:faces[f]) if((covered[e]&used).none()) local.push_back(e);
        if(int(local.size())<best) {
            best=local.size(); choices=local;
            if(best==0) return;
            if(best==1) break;
        }
    }
    for(int e:choices) covers(used|covered[e],fixed|bit(e));
}

struct Search {
    int K;
    bool conditioned, wider;
    uint64_t nodes=0;
    Mask witness=0;
    Mask inert(Mask f) const {return conditioned? f|first|second:f;}
    bool valid(Mask f) const {
        if((f&first)!=first || (f&second) || count(f)>15 || !forest(f,wider)) return false;
        Mask r=all&~inert(f);
        while(r) if(weighted(take(r),inert(f))<18-K) return false;
        return true;
    }
    bool dfs(Mask fixed,Mask free) {
        ++nodes;
        for(;;) {
            if((fixed&free) || count(fixed)>15 || !forest(fixed,wider)) return false;
            Mask undecided=all&~(fixed|free);
            // Forest monotonicity: reject every impossible single addition.
            Mask changed=0;
            for(Mask u=undecided;u;) {
                int e=take(u);
                if(count(fixed)==15 || !forest(fixed|bit(e),wider)) changed|=bit(e);
            }
            if(changed) {free|=changed;continue;}
            Mask forced=0;
            Mask available=inert(fixed|undecided);
            Mask measured=all&~inert(fixed);
            for(Mask m=measured;m;) {
                int e=take(m);
                int maximum=weighted(e,available);
                if(maximum<18-K) {
                    if(free&bit(e)) return false;
                    forced|=bit(e);
                } else if((free&bit(e)) && maximum==18-K) {
                    forced|=partner[e]&undecided;
                }
            }
            if(forced) { fixed|=forced; continue; }
            break;
        }
        if(valid(fixed)) { witness=fixed; return true; }
        Mask undecided=all&~(fixed|free);
        if(!undecided) return false;
        // Choose a candidate that helps many currently unsatisfied rows.
        // This affects order only; both Boolean branches are explored.
        int best=-1, score=-1;
        for(Mask u=undecided;u;) {
            int e=take(u);
            int val=0;
            for(Mask m=(partner[e]|bit(e))&~inert(fixed);m;) {
                int j=take(m);
                if(weighted(j,inert(fixed))>=18-K) continue;
                int slack=weighted(j,inert(fixed|undecided))-(18-K);
                val+=(free&bit(j)?16:4)*(20-slack);
            }
            if(val>score){best=e;score=val;}
        }
        return dfs(fixed|bit(best),free) || dfs(fixed,free|bit(best));
    }
};

int main(int argc,char** argv) {
    geometry();
    if(argc==1) {
        covers({},0);
        std::cout<<"exact covers "<<covers_count<<" C1 "<<compatible_count<<std::endl;
        return 0;
    }
    assert(argc==4);
    Search s{std::stoi(argv[1]),std::stoi(argv[2])!=0,std::stoi(argv[3])!=0};
    bool found=s.dfs(first,second);
    std::cout<<"K "<<s.K<<" conditioned "<<s.conditioned<<" wider "<<s.wider
        <<" feasible "<<found<<" nodes "<<s.nodes;
    if(found) {
        assert(s.valid(s.witness));
        std::cout<<" witness";
        for(Mask m=s.witness;m;) std::cout<<" "<<take(m);
    }
    std::cout<<std::endl;
}
