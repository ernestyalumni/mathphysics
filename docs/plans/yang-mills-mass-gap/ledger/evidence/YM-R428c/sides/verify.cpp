// Independent directed MPFR bin check. Compare inverse sinh with the
// algebraic-exponential test in bins.py for every finite orbit.
#include <mpfr.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#define CHECK(x) do {if(!(x)){std::fprintf(stderr,"failure on line %d\n",__LINE__);std::exit(2);}}while(false)
struct Real {
    mpfr_t x;
    Real(){mpfr_init2(x,140);}
    Real(const Real&)=delete;
    ~Real(){mpfr_clear(x);}
};
using U=uint32_t;
struct Face {
    mpfr_rnd_t dir;
    Real pi,den,t;
    std::vector<Real> s;
    const U side,H;
    Face(U L,U h,mpfr_rnd_t d):dir(d),s(L+1),side(L),H(h) {
        mpfr_const_pi(pi.x,d);
        mpfr_const_pi(den.x,d==MPFR_RNDD?MPFR_RNDU:MPFR_RNDD);
        for(U k=0;k<=side;++k) {
            mpfr_mul_ui(t.x,pi.x,k,d);
            mpfr_div_ui(t.x,t.x,2*(L+1),d);
            // All arguments are in the increasing part of sine.
            CHECK(mpfr_cmp_d(t.x,1.57)<0);
            mpfr_sin(t.x,t.x,d);
            mpfr_sqr(s[k].x,t.x,d);
        }
    }
    void eval(U a,U b,U c) {
        mpfr_add(t.x,s[a].x,s[b].x,dir);
        mpfr_add(t.x,t.x,s[c].x,dir);
        mpfr_sqrt(t.x,t.x,dir);
        mpfr_asinh(t.x,t.x,dir);
        mpfr_mul_ui(t.x,t.x,2*side*H,dir);
        mpfr_div(t.x,t.x,den.x,dir);
    }
};
void verify(const char* name) {
    FILE* in=std::fopen(name,"rb"); CHECK(in);
    U hdr[3]; CHECK(std::fread(hdr,4,3,in)==3);
    const U L=hdr[0],H=hdr[1];
    CHECK(H==8192 && 8<=L && L<=128);
    Face lo(L,H,MPFR_RNDD),hi(L,H,MPFR_RNDU);
    U n=0,total=0;
    for(U a=0;a<=L;++a) for(U b=a;b<=L;++b) if(b) for(U c=b;c<=L;++c){
        U r[5]; CHECK(std::fread(r,4,5,in)==5);
        CHECK(r[0]==a && r[1]==b && r[2]==c);
        lo.eval(a,b,c);hi.eval(a,b,c);
        CHECK(mpfr_cmp_ui(lo.t.x,r[3])>0 && mpfr_cmp_ui(hi.t.x,r[3]+1)<0);
        U permutations=6/((1+(a==b))*(1+(b==c))+(a==c)*2);
        CHECK(r[4]==permutations*(1+(a>0)));
        total+=r[4]; ++n;
    }
    CHECK(std::fgetc(in)==EOF && std::feof(in) && !std::fclose(in));
    CHECK(n==hdr[2] && total==(2*L+3)*L*L);
    std::printf("L %u orbits %u species %u directed bins agree\n",L,n,total);
}
int main(int argc,char**argv) {
    CHECK(argc==7);
    for(int i=1;i<argc;++i)verify(argv[i]);
    mpfr_free_cache();
}
