// L2b. Signed cube generator using prime valuations and digit-by-digit roots.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <numeric>
#include <unordered_map>
#include <vector>
using namespace std;
using U=uint32_t;
using W=uint64_t;
using Z=int64_t;
using Big=unsigned __int128;
constexpr W Q=W(1)<<60;
constexpr U NS=798849;
struct Arc {U j; int32_t p; U q;};
struct Raw {U i; Arc a;};
static_assert(sizeof(Raw)==16);
void require(bool ok,const char* s) {
    if (!ok) { fprintf(stderr,"failure: %s\n",s); exit(1); }
}
template<typename T> void save(FILE* f,const vector<T>& v) {
    require(fwrite(v.data(),sizeof(T),v.size(),f)==v.size(),"save");
}
int edge(int v,int d) {return 4*d+((v>>((d+1)%3))&1)+2*((v>>((d+2)%3))&1);}
int lab(W w,int e) {return (w>>(4*e))&15;}
using Val=array<int16_t,6>;
void factor(Val& z, U x, int sign) {
    constexpr U primes[]={2,3,5,7,11,13};
    require(x>0,"zero factor");
    for(int d=0;d<6 && x>1;++d) {
        while(x%primes[d]==0) {
            z[d]+=sign; x/=primes[d];
        }
    }
    require(x==1,"unexpected prime");
}
Val metric(W w) {
    Val z{};
    for(int e=0;e<12;e++) factor(z,lab(w,e)+1,1);
    for(int v=0;v<8;v++) {
        int a=lab(w,edge(v,0)),b=lab(w,edge(v,1)),c=lab(w,edge(v,2));
        int h=(a+b+c)/2;
        require(a+b+c==2*h && max({a,b,c})<=h && h<=13,"vertex");
        for(int f:{h+1,h-a,h-b,h-c})
            for(int j=2;j<=f;j++) factor(z,j,-1);
    }
    return z;
}
Val image(Val z,Arc a) {
    factor(z,abs(a.p),1); factor(z,a.q,-1); return z;
}
W radical(W u,W d) {
    require(u>0 && u<=d && d<=14400000000ULL,"unit norm");
    if(u==d) return Q;
    W r=0; Big rem=u;
    for(int i=0;i<60;i++) {
        rem*=4;
        Big test=(Big(4)*r+1)*d;
        bool one=rem>=test;
        if(one) rem-=test;
        r=2*r+one;
        require(rem<(Big(2)*r+1)*d,"root bracket");
    }
    require(r && r<Q,"coefficient");
    return r;
}
using Perm=array<int,12>;
vector<Perm> group() {
    vector<Perm> g;
    array<int,3> p{0,1,2};
    do {
        for(int t=0;t<8;t++) {
            Perm e; e.fill(-1);
            for(int v=0;v<8;v++) {
                int w=t;
                for(int a=0;a<3;a++) w^=((v>>a)&1)<<p[a];
                for(int d=0;d<3;d++) {
                    int x=edge(v,d),y=edge(w,p[d]);
                    require(e[x]<0 || e[x]==y,"endpoint consistency");
                    e[x]=y;
                }
            }
            g.push_back(e);
        }
    } while(next_permutation(p.begin(),p.end()));
    vector<Perm> gen={g[0]};
    for(U i=0;i<gen.size();i++) for(int d:{1,2,4,8,16}) {
        Perm a;
        for(int j=0;j<12;j++) a[j]=gen[i][g[d][j]];
        if(find(gen.begin(),gen.end(),a)==gen.end()) gen.push_back(a);
    }
    auto ordered=g;
    sort(ordered.begin(),ordered.end()); sort(gen.begin(),gen.end());
    require(ordered==gen && gen.size()==48,"cube generators");
    return g;
}
int main(int argc,char** argv) {
    require(argc==5,"prepare wide.bin weights.bin R D");
    int R=atoi(argv[3]),D=atoi(argv[4]);
    require((R==24 || R==28 || R==32) && (D==20 || D==24) && D+4<=R,"ranges");
    FILE* f=fopen(argv[1],"rb");
    W count;
    require(f && fread(&count,8,1,f)==1 && count==NS,"words");
    vector<U> new_id(count,NS);
    vector<W> word;
    vector<U> degree;
    vector<Val> norm;
    unordered_map<W,U> address;
    address.reserve(count);
    for(U i=0;i<count;i++) {
        W w;
        require(fread(&w,8,1,f)==1,"word");
        U r=0;
        for(int e=0;e<12;e++) r+=lab(w,e);
        if(int(r)>R+4) continue;
        new_id[i]=word.size();
        require(address.emplace(w,word.size()).second && (word.empty() || word.back()<w),"index");
        word.push_back(w); degree.push_back(r); norm.push_back(metric(w));
    }
    U n=word.size();
    vector<U> first(n+1,0);
    vector<Arc> graph;
    graph.reserve(R==32?26850708:96*n);
    Raw m; U num=0,prev=0;
    for(;;) {
        auto r=fread(&m,1,16,f); if(!r) break;
        ++num;
        require(r==16 && m.i<count && m.a.j<count && m.i>=prev,"record"); prev=m.i;
        U i=new_id[m.i],j=new_id[m.a.j];
        if(i==NS || j==NS) {
            require((i==NS || int(degree[i])>R) && (j==NS || int(degree[j])>R),"lost exit");
            continue;
        }
        require(m.a.p!=0 && abs(Z(m.a.p))<=506250000 && m.a.q && m.a.q<=10000,"fraction");
        m.a.j=j;
        graph.push_back(m.a); ++first[i+1];
    }
    require(num==26850708 && feof(f) && !ferror(f) && !fclose(f),"end graph");
    partial_sum(first.begin(),first.end(),first.begin());
    for(U i=0;i<n;i++) {
        require(first[i+1]-first[i]<=96,"row degree");
        sort(graph.begin()+first[i],graph.begin()+first[i+1],
             [](Arc a,Arc b){return a.j<b.j;});
        for(U p=first[i]+1;p<first[i+1];p++) require(graph[p-1].j<graph[p].j,"simple row");
    }
    auto find_arc=[&](U i,U j)->Arc {
        U a=first[i],b=first[i+1];
        while(a<b) {U k=(a+b)/2; if(graph[k].j<j) a=k+1; else b=k;}
        require(a<first[i+1] && graph[a].j==j,"missing entry");
        return graph[a];
    };
    vector<U> offset{0},column,rows,reps,start{0},boundary;
    vector<Z> coeff;
    vector<int> active(n);
    U nnz=0;
    for(auto a:graph) nnz+=(int(degree[a.j])<=R);
    column.reserve(nnz); coeff.reserve(nnz);
    map<pair<W,W>,W> values;
    for(U i=0;i<n;i++) {
        if(int(degree[i])<=D) rows.push_back(i);
        for(U p=first[i];p<first[i+1];++p) {
            Arc a=graph[p],b=find_arc(a.j,i);
            require((a.p>0)==(b.p>0),"sign");
            if(i<a.j) require(image(norm[a.j],a)==image(norm[i],b),"metric balance");
            if(int(degree[a.j])>R) continue;
            W u=W(abs(a.p))*abs(b.p),d=144ULL*a.q*b.q,g=gcd(u,d);
            u/=g; d/=g;
            W& v=values[{u,d}];
            if(!v) v=radical(u,d);
            column.push_back(a.j); coeff.push_back(a.p<0?-Z(v):Z(v));
            require(++active[a.j]<=96,"column degree");
        }
        offset.push_back(column.size());
    }
    auto action=group();
    auto act=[&](U i,const Perm& p)->U {
        W w=word[i],t=0;
        for(int j=0;j<12;j++) t|=W(lab(w,j))<<(4*p[j]);
        return address.at(t);
    };
    for(int d:{1,2,4,8,16}) {
        vector<U> perm(n);
        vector<bool> seen(n);
        for(U i=0;i<n;i++) {
            U j=perm[i]=act(i,action[d]);
            require(!seen[j] && norm[i]==norm[j] && degree[i]==degree[j],"signed action");
            seen[j]=true;
        }
        for(U i=0;i<n;i++) for(U p=first[i];p<first[i+1];p++) {
            Arc a=graph[p],b=find_arc(perm[i],perm[a.j]);
            require(a.p==b.p && a.q==b.q,"signed covariance");
        }
    }
    vector<bool> used(n);
    FILE* o=fopen("orbits.txt","wx");
    require(o,"orbit file");
    for(U i=0;i<n;i++) if(!used[i]) {
        vector<U> group_ids;
        for(const auto& p:action) group_ids.push_back(act(i,p));
        sort(group_ids.begin(),group_ids.end());
        group_ids.erase(unique(group_ids.begin(),group_ids.end()),group_ids.end());
        require(group_ids.front()==i && 48%group_ids.size()==0,"orbit");
        fprintf(o,"%u %zu",degree[i],group_ids.size());
        for(auto j:group_ids) {
            require(!used[j] && degree[j]==degree[i],"collision");
            used[j]=true; fprintf(o," %u",j);
        }
        fprintf(o,"\n");
        if(int(degree[i])<=D) reps.push_back(i);
        if(int(degree[i])>R) {
            boundary.insert(boundary.end(),group_ids.begin(),group_ids.end());
            start.push_back(boundary.size());
        }
    }
    require(!ferror(o) && !fclose(o),"close orbits");
    vector<Z> wt(820);
    FILE* u=fopen(argv[2],"rb");
    require(u && fread(wt.data(),8,820,u)==820 && fgetc(u)==EOF && !ferror(u) && !fclose(u),"weights");
    vector<U> sizes{n,nnz,U(reps.size()),U(rows.size()),U(start.size()-1),U(boundary.size()),81,10};
    require(rows.size()==(D==20?8168:30388) && reps.size()==(D==20?291:904),"external rows");
    FILE* out=fopen("input.bin","wbx");
    require(out,"output");
    save(out,sizes); save(out,offset); save(out,column); save(out,coeff); save(out,reps);
    save(out,rows); save(out,start); save(out,boundary); save(out,wt);
    require(!fclose(out),"close input");
    printf("R %d D %d sizes",R,D);
    for(auto x:sizes) printf(" %u",x);
    printf("\nmetric pairs %zu signed comparisons %zu roots %zu\n",
           graph.size()/2,5*graph.size(),values.size());
}
