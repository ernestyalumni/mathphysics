// L5d primary. Newton identities in the color fugacity with exact energy convolutions.
#include "common.hpp"

namespace rankheat {
using Vec=std::vector<U>;
struct Transform {
    U p, inverse, n;
    W reciprocal;
    Vec fw,bw;
    explicit Transform(const Parameters& t):p(t.p),n(t.size),fw(n),bw(n){
        U x=p;
        for(int i=0;i<5;++i) x*=2u-p*x;
        inverse=0u-x;
        REQUIRE(inverse*p==0xffffffffu);
        reciprocal=~W(0)/p;
        for(U len=1;len<n;len*=2){
            U a=make(power(t.root,n/(len*2),p));
            U b=make(power(power(t.root,p-2,p),n/(len*2),p));
            fw[len]=bw[len]=make(1);
            for(U j=1;j<len;++j) {
                fw[len+j]=mul(fw[len+j-1],a);
                bw[len+j]=mul(bw[len+j-1],b);
            }
        }
    }
    U make(U a) const {return (W(a)<<32)%p;}
    U plus(U a,U b) const {U t=a+b;return t>=p?t-p:t;}
    U sub(U a,U b) const {return a>=b?a-b:a+p-b;}
    U redc(W a) const {
        U t=U(a)*inverse;
        U v=(a+W(t)*p)>>32;
        return v>=p?v-p:v;
    }
    U mul(U a,U b)const{return redc(W(a)*b);}
    U reduce_sum(W s) const {
        // s < 2^64, quotient by reciprocal misses at most one.
        W approx=(__uint128_t(s)*reciprocal)>>64;
        W v=s-approx*p;
        return redc(v>=p?v-p:v);
    }
    void forward(Vec& v) const {
        for(U len=n/2;len;len/=2){
            for(U i=0;i<n;i+=len*2)for(U j=0;j<len;++j) {
                U a=v[i+j], b=v[i+j+len];
                v[i+j]=plus(a,b);
                v[i+j+len]=mul(sub(a,b),fw[len+j]);
            }
        }
    }
    void inverse_transform(Vec& v) const {
        for(U len=1;len<n;len*=2){
            for(U i=0;i<n;i+=len*2)for(U j=0;j<len;++j) {
                U a=v[i+j], b=mul(v[i+j+len],bw[len+j]);
                v[i+j]=plus(a,b);
                v[i+j+len]=sub(a,b);
            }
        }
        U inv=make(power(n,p-2,p));
        for(auto &x:v)x=mul(x,inv);
    }
};

Vec shells(const Parameters& t) {
    Vec bins(t.len);
    // Enumerate weakly sorted triples and restore the orbit size.
    for(U a=0;a<t.cutoff;++a) for(U b=std::max(a,1u);b<t.cutoff;++b)
    for(U c=b;c<t.cutoff;++c){
        W v=W(a*a+b*b+c*c)*t.h*t.h;
        if(v>=W(t.len)*t.len)break;
        U j=static_cast<U>(std::sqrt(double(v)));
        while(W(j)*j>v)--j;
        while(W(j+1)*(j+1)<=v)++j;
        if(t.higher && W(j)*j<v)++j;
        if(j<t.len)bins[j]+=(a==c?1:(a==b||b==c?3:6))*(a?2:1);
    }
    return bins;
}

Vec solve(const Parameters &t) {
    const U n=t.size;
    const Vec g=shells(t);
    const U mincost=std::find_if(g.begin(),g.end(),[](U x){return x!=0;})-g.begin();
    REQUIRE(g[mincost]==3);
    const U max_order=(t.len-1)/mincost;
    Transform op(t);
    std::vector<Vec> f(max_order+1), gs(max_order+1);
    Vec singlet(n,op.make(1)), neutral(n,op.make(1));
    f[0]=neutral;
    std::vector<W> accum(n);
    for(U a=1;a<=max_order;++a){
        auto &r=gs[a];
        r.assign(n,0);
        for(U k=mincost;k*a<t.len;++k)if(g[k])r[k*a]=op.make(g[k]);
        op.forward(r);
        auto &v=f[a];
        v.assign(n,0);
        // At most 16 products of two residues below 2^30 in each sum.
        for(U j=1;j<=a;++j){
            auto &lhs=gs[j]; auto &rhs=f[a-j];
            if(j%16==1){
                for(U k=0;k<n;++k)accum[k]=W(lhs[k])*rhs[k];
            } else {
                for(U k=0;k<n;++k)accum[k]+=W(lhs[k])*rhs[k];
            }
            if(j%16==0 || j==a)
                for(U k=0;k<n;++k)v[k]=op.plus(v[k],op.reduce_sum(accum[k]));
        }
        op.inverse_transform(v);
        U divisor=op.make(power(a,t.p-2,t.p));
        for(U k=0;k<t.len;++k)v[k]=op.mul(v[k],divisor);
        REQUIRE(v[a*mincost]==op.make((a+1)*(a+2)/2));
        std::fill(v.begin()+t.len,v.end(),0);
        op.forward(v);
        for(U k=0;k<n;++k){
            neutral[k]=op.plus(neutral[k],v[k]);
            U term=op.mul(v[k],op.sub(v[k],f[a-1][k]));
            singlet[k]=op.plus(singlet[k],term);
        }
        if(a%32==0)std::fprintf(stderr,"order %u/%u\n",a,max_order);
    }
    op.inverse_transform(singlet);
    std::fill(singlet.begin()+t.len,singlet.end(),0);
    op.forward(singlet);
    for(U k=0;k<n;++k)singlet[k]=op.mul(singlet[k],neutral[k]);
    op.inverse_transform(singlet);
    singlet.resize(t.len);
    for(auto &x:singlet)x=op.redc(x);
    return singlet;
}
}
int main(int argc,char **argv) {
    using namespace rankheat;
    Parameters t(argc,argv);
    t.write(solve(t));
    std::fprintf(stderr,"Newton completed u=1/%u %s p=%u\n",t.u,t.higher?"up":"down",t.p);
}
