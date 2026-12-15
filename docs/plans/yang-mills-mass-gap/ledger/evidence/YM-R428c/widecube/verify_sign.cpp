// L2a. In addition to full comparisons, reconstruct the earlier binary
// without relying on a lookup table of its row positions or indices.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
using namespace std;
using Word=uint64_t;
struct Move { uint32_t i,j; int32_t p; uint32_t d; };
static_assert(sizeof(Move)==16);
void require(bool x,const char* what) {
    if(!x) { fprintf(stderr,"failed %s\n",what); exit(1); }
}
int lab(Word w,int e) { return (w>>(4*e))&15; }
int edge(int v,int a) { return 4*a+((v>>((a+1)%3))&1)+2*((v>>((a+2)%3))&1); }
int verify_word(Word w) {
    int s=0,m=0;
    for(int i=0;i<12;i++) { s+=lab(w,i); m=max(m,lab(w,i)); }
    require((w>>48)==0 && s%2==0 && s<=36 && 4*m<=s,"word");
    for(int v=0;v<8;v++) {
        int a=lab(w,edge(v,0)),b=lab(w,edge(v,1)),c=lab(w,edge(v,2));
        require((a+b+c)%2==0 && abs(a-b)<=c && c<=a+b,"vertex");
    }
    return s;
}
struct Stats {
    int r=0,inside=0,nexit=0,nreached=0,negative=0,counts[3]={};
    vector<bool> seen;
    void check(const Move& m,int s,int t) {
        if (s>r || t<=r) return;
        require((s==r || s==r-2) && (t==r+2 || t==r+4),"crossing");
        if(!seen[m.j]) { seen[m.j]=true; ++nreached; }
        ++nexit; negative+=m.p<0;
        counts[s<r?0:t==r+2?1:2]++;
    }
    void report() {
        require(negative==0 && nexit>0 && counts[0] && counts[1] && counts[2],"positive exits");
        printf("CUT %d states %d exits %d reached %d negative %d from_Rm2_to_Rp2 %d from_R_to_Rp2 %d from_R_to_Rp4 %d\n",
               r,inside,nexit,nreached,negative,counts[0],counts[1],counts[2]);
    }
};
int main(int argc,char** argv) {
    require(argc==3,"verify wide.bin new_legacy.bin");
    FILE *in=fopen(argv[1],"rb"), *out=fopen(argv[2],"wbx");
    require(in && out,"open files");
    Word n=0;
    require(fread(&n,8,1,in)==1 && 30388<n && n<4000000,"state count");
    vector<Word> w(n),sub;
    vector<int> degree(n),mapping(n,-1);
    require(fread(w.data(),8,n,in)==n,"state read");
    Stats a[3];
    for(int b=0;b<3;b++) { a[b].r=24+4*b; a[b].seen.resize(n); }
    for(size_t i=0;i<n;i++) {
        require(!i || w[i]>w[i-1],"strict order");
        int s=degree[i]=verify_word(w[i]);
        for(auto& x:a) x.inside+=(s<=x.r);
        if (s<=24) { mapping[i]=int(sub.size()); sub.push_back(w[i]); }
    }
    Word k=sub.size();
    require(k==30388 && fwrite(&k,8,1,out)==1 && fwrite(sub.data(),8,k,out)==k,"legacy");
    int face[4096];
    fill(face,face+4096,-1);
    for(int f=0;f<6;f++) {
        int flags=0;
        for(int v=0;v<8;v++) if(((v>>(f/2))&1)==(f&1))
            for(int d=0;d<3;d++) if(d!=f/2) flags|=1<<edge(v,d);
        require(face[flags]==-1,"face"); face[flags]=f;
    }
    int64_t prev=-1;
    int old=0,total=0,classes[3][3]={};
    Move m;
    for(;;) {
        size_t nr=fread(&m,1,sizeof(m),in);
        if(!nr) break;
        require(nr==16 && m.i<n && m.j<n && m.i!=m.j && m.p && m.d && m.d<=10000 &&
                abs(int64_t(m.p))<=506250000 && gcd(abs(int64_t(m.p)),m.d)==1,"rational");
        int s=degree[m.i],t=degree[m.j],z=0,raised=0,mask=0,flags=0;
        for(int e=0;e<12;e++) {
            int d=lab(w[m.j],e)-lab(w[m.i],e);
            if(!d) continue;
            require(abs(d)==1 && z<4,"one link");
            mask|=(d>0)<<z; raised+=d>0; flags|=1<<e; z++;
        }
        require(z==4 && face[flags]>=0 && t-s==2*raised-4,"oriented face");
        // Two successive pairs in the sorted face list are the two axes.
        int a0=(mask&1)+((mask>>1)&1), b0=((mask>>2)&1)+((mask>>3)&1);
        require((m.p<0)==(a0*b0==1),"adjacent raisers");
        classes[a0][b0]++;
        int64_t rank=m.i*96+face[flags]*16+mask;
        require(rank>prev,"canonical order"); prev=rank;
        ++total;
        for(auto& x:a) x.check(m,s,t);
        if (s<=24 && t<=24) {
            m.i=mapping[m.i]; m.j=mapping[m.j]; ++old;
            require(fwrite(&m,16,1,out)==1,"write");
        }
    }
    require(feof(in) && !ferror(in) && !fclose(in) && !fclose(out) && old==687912,"end");
    printf("FULL %zu moves %d legacy %zu moves %d\n",w.size(),total,sub.size(),old);
    for(int i=0;i<=2;i++) for(int j=0;j<=2;j++) {
        require(classes[i][j]>0,"sign class absent");
        printf("RAISED %d %d moves %d sign %d\n",i,j,classes[i][j],i*j==1?-1:1);
    }
    for(auto& x:a) x.report();
}
