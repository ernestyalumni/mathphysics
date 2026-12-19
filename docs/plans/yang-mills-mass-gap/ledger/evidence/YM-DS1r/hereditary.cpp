#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <vector>
#include <boost/multiprecision/cpp_int.hpp>

using Cap=boost::multiprecision::uint256_t;
using Wide=boost::multiprecision::uint512_t;
using Signed=boost::multiprecision::int512_t;
constexpr int sites=256, links=1024;
constexpr uint64_t scale=10000000000ULL;
std::vector<std::array<int,4>> plaq;
std::array<std::vector<int>,links> incidence;
std::array<bool,64> fixed{};
std::array<int,64> weight{};
std::array<std::array<int,64>,64> partners{};
int advance(int x,int a) {
    int s=1<<(2*a);
    return (x&~(3*s))|(((x/s+1)%4)*s);
}
int cell(int e) {
    int x=e/4, y=0;
    for(int a=0;a<4;++a) y|=((x>>(2*a))&1)<<a;
    return 4*y+e%4;
}
int representative(int c) {
    int x=0;for(int a=0;a<4;++a) x|=((c/4>>a)&1)<<(2*a);
    return 4*x+c%4;
}
bool free_link(int e){return !fixed[cell(e)];}
void geometry(){
    const std::array<std::pair<const char*,int>,15> forest{{
        {"0000",0},{"0000",1},{"0000",2},{"0000",3},
        {"1100",0},{"1100",2},{"1010",2},{"1010",3},
        {"0110",1},{"1001",3},{"0101",1},{"0011",1},
        {"1011",1},{"0111",0},{"1111",2}
    }};
    for(auto [s,a]:forest){
        int x=0;for(int i=0;i<4;++i)x|=(s[i]-'0')<<i;
        fixed[4*x+a]=true;
    }
    for(int x=0;x<sites;++x)for(int a=0;a<4;++a)for(int b=a+1;b<4;++b){
        int i=plaq.size();
        plaq.push_back({4*x+a,4*advance(x,a)+b,4*advance(x,b)+a,4*x+b});
        for(int e:plaq.back())incidence[e].push_back(i);
    }
    for(int e=0;e<links;++e)assert(incidence[e].size()==6);
    std::map<int,int> hist;
    for(int c=0;c<64;++c){
        int e=representative(c), bare=0;
        for(int p:incidence[e])for(int k:plaq[p])if(k!=e){
            ++bare;
            if(!fixed[c]&&free_link(k)) ++partners[c][cell(k)];
        }
        assert(bare==18);
        if(!fixed[c])++hist[std::accumulate(partners[c].begin(),partners[c].end(),0)];
    }
    const std::map<int,int> expected{{10,1},{11,6},{12,5},{13,13},{14,11},{15,13}};
    assert(hist==expected);
    for(int i=0;i<64;++i)for(int j=0;j<64;++j)assert(partners[i][j]==partners[j][i]);
    std::array<double,64>w{};
    for(int i=0;i<64;++i)w[i]=fixed[i]?0:1;
    for(int t=0;t<200;++t){
        std::array<double,64>v{};
        for(int i=0;i<64;++i)for(int j=0;j<64;++j)v[i]+=partners[i][j]*w[j];
        double max=*std::max_element(v.begin(),v.end());
        for(int i=0;i<64;++i)w[i]=v[i]/max;
    }
    for(int i=0;i<64;++i)if(!fixed[i]){
        weight[i]=std::lround(1000000*w[i]);
        assert(weight[i]>0&&weight[i]<=1000000);
        std::cout<<"weight "<<i<<" "<<weight[i]<<"\n";
    }
}
struct Fraction {
    Wide num=0,den=1;
    bool less(const Fraction& other)const{return num*other.den<other.num*den;}
};
struct Edge{int to,rev,cost;Cap capacity;};
using Graph=std::vector<std::vector<Edge>>;
void arc(Graph& G,int a,int b,int cost,const Cap& capacity){
    int i=G[a].size(),j=G[b].size();
    G[a].push_back({b,j,cost,capacity});G[b].push_back({a,i,-cost,0});
}
uint64_t solves=0;
Fraction transport(const std::vector<Cap>& a,const std::vector<Cap>& b,const std::vector<int>& w){
    ++solves;
    int n=a.size(),source=n,sink=n+1,nodes=n+2;
    Cap A=std::accumulate(a.begin(),a.end(),Cap(0));
    Cap B=std::accumulate(b.begin(),b.end(),Cap(0)),den=A*B,total=0,demand=0;
    Graph G(nodes);
    for(int i=0;i<n;++i){
        Cap p=a[i]*B,q=b[i]*A;
        if(p>q){arc(G,source,i,0,p-q);total+=p-q;}
        if(q>p){arc(G,i,sink,0,q-p);demand+=q-p;}
    }
    assert(total==demand && total<=den);
    if(total==0)return {};
    for(int i=0;i<n;++i)for(int j=0;j<(int)w.size();++j)
        arc(G,i,i^(1<<j),w[j],total);
    std::vector<int> potential(nodes,0);
    constexpr int inf=1000000000;
    Signed cost=0;
    Cap left=total;
    while(left>0){
        std::vector<int> dist(nodes,inf),prev(nodes,-1),idx(nodes,-1);
        std::vector<bool> used(nodes,false);
        dist[source]=0;
        for(int i=0;i<nodes;++i){
            int u=-1;
            for(int j=0;j<nodes;++j)if(!used[j]&&(u<0||dist[j]<dist[u]))u=j;
            if(u<0||dist[u]==inf)break;
            used[u]=true;
            for(int j=0;j<(int)G[u].size();++j){
                auto& e=G[u][j];
                if(!e.capacity)continue;
                int c=e.cost+potential[u]-potential[e.to];
                assert(c>=0);
                if(dist[u]+c<dist[e.to]){
                    dist[e.to]=dist[u]+c;prev[e.to]=u;idx[e.to]=j;
                }
            }
        }
        assert(prev[sink]>=0);
        for(int i=0;i<nodes;++i)if(dist[i]!=inf)potential[i]+=dist[i];
        Cap push=left;
        for(int v=sink;v!=source;v=prev[v]) push=std::min(push,G[prev[v]][idx[v]].capacity);
        assert(push>0);
        for(int v=sink;v!=source;v=prev[v]){
            auto& e=G[prev[v]][idx[v]];
            cost+=Signed(push)*e.cost;
            e.capacity-=push;G[v][e.rev].capacity+=push;
        }
        left-=push;
    }
    for(auto& e:G[source])assert(e.capacity==0);
    for(auto& e:G[sink])assert(G[e.to][e.rev].capacity==0);
    assert(cost>=0&&cost<=Signed(den)*std::accumulate(w.begin(),w.end(),0));
    return {Wide(cost),Wide(den)};
}

struct Field{
    int w,f,a;
    auto operator<=>(const Field&) const=default;
};
struct Key{
    std::vector<Field> fields;
    bool whole;
    auto operator<=>(const Key&) const=default;
};
std::map<Key,Fraction> cache;
std::array<Cap,22> pow47,pow40;
struct Enumeration{
    const Key& key;
    int m,M;
    std::vector<int> u,v,w;
    Fraction maximum;
    Enumeration(const Key& k):key(k),m(k.fields.size()),M(5*m+1),u(m),v(m),w(m){
        for(int i=0;i<m;++i)w[i]=key.fields[i].w;
    }
    void leaf(){
        // A simultaneous reversal of all affected signs exchanges the two laws.
        int first=0;for(int t:v)if(t){first=t;break;}
        if(first<=0)return;
        for(int sign : {1,-1}){
            if(key.whole&&sign<0)continue;
            std::vector<Cap> a(1<<m),b(1<<m);
            for(int mask=0;mask<(1<<m);++mask){
                int prod=sign,ea=0,eb=0;
                for(int i=0;i<m;++i){
                    int y=(mask>>i&1)?1:-1;
                    prod*=y;ea+=(u[i]+v[i])*y;eb+=(u[i]-v[i])*y;
                }
                ea+=prod;eb+=prod;
                int pa=(ea+M)/2,pb=(eb+M)/2;
                assert((ea+M)%2==0&&(eb+M)%2==0&&pa>=0&&pa<=M&&pb>=0&&pb<=M);
                a[mask]=pow47[pa]*pow40[M-pa];
                b[mask]=pow47[pb]*pow40[M-pb];
            }
            auto c=transport(a,b,w);
            if(maximum.less(c))maximum=c;
        }
    }
    void visit(int i){
        if(i==m){leaf();return;}
        auto [wit,f,a]=key.fields[i];
        int other=5-f-a;assert(other>=0);
        for(int y=-other;y<=other;y+=2)for(int z=-a;z<=a;z+=2){
            u[i]=f+y;v[i]=z;visit(i+1);
        }
    }
};
Fraction evaluate(Key key){
    std::sort(key.fields.begin(),key.fields.end());
    if(auto it=cache.find(key);it!=cache.end())return it->second;
    Enumeration e(key);e.visit(0);
    cache.emplace(key,e.maximum);return e.maximum;
}
Field field(int i,int p,int k){
    int f=0,a=0;
    for(int pp:incidence[i])if(pp!=p){
        bool all_fixed=true,touched=false;
        for(int e:plaq[pp])if(e!=i){
            if(free_link(e))all_fixed=false;
            if(e==k)touched=true;
        }
        f+=all_fixed;a+=touched;
    }
    return {weight[cell(i)],f,a};
}
int main(){
    geometry();
    pow47[0]=pow40[0]=1;
    for(int i=1;i<=21;++i){pow47[i]=47*pow47[i-1];pow40[i]=40*pow40[i-1];}
    assert(310*609>49*3809); // exact class-ceiling comparison.
    std::cout<<"class ceiling comparison 188790 > 186641\n";
    uint64_t worst=0,pairs=0;int worst_class=-1;
    for(int c=0;c<64;++c)if(!fixed[c]){
        int k=representative(c);
        std::vector<int> candidates;
        for(int pp:incidence[k])for(int e:plaq[pp])if(e!=k&&free_link(e))
            for(int p:incidence[e])if(std::find(plaq[p].begin(),plaq[p].end(),k)==plaq[p].end())
                candidates.push_back(p);
        std::sort(candidates.begin(),candidates.end());
        candidates.erase(std::unique(candidates.begin(),candidates.end()),candidates.end());
        pairs+=candidates.size();
        uint64_t sum=0;
        for(int p:candidates){
            std::vector<Field> fields;
            for(int e:plaq[p])if(free_link(e))fields.push_back(field(e,p,k));
            int all=(1<<fields.size())-1;
            Fraction max;
            for(int mask=1;mask<=all;++mask){
                Key key{{},mask==all};
                for(int i=0;i<(int)fields.size();++i)if(mask>>i&1)key.fields.push_back(fields[i]);
                auto v=evaluate(key);
                if(max.less(v))max=v;
            }
            Wide numerator=max.num*scale,denominator=max.den*weight[c];
            Wide upper=(numerator+denominator-1)/denominator;
            assert(upper<std::numeric_limits<uint64_t>::max());
            sum+=upper.convert_to<uint64_t>();
        }
        if(sum>worst){worst=sum;worst_class=c;}
        std::cout<<"row "<<c<<" blocks "<<candidates.size()<<" upper "<<sum
            <<" denominator "<<6*scale<<" transport_calls "<<solves<<" patterns "<<cache.size()<<std::endl;
    }
    assert(pairs==2604);
    std::cout<<"complete pairs "<<pairs<<" worst "<<worst_class<<" upper "
        <<worst<<"/"<<6*scale<<" passes "<<(worst<6*scale)
        <<" solves "<<solves<<" patterns "<<cache.size()<<std::endl;
}
