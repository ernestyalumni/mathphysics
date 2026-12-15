// L5d comparison. Formal determinant via finite-field angular quadrature.
#include "common.hpp"
#include <flint/nmod_poly.h>
namespace rankheat {
using Vec = std::vector<U>;

Vec independent_weights(const Parameters &t) {
    Vec mult(t.len);
    // Raw Cartesian labels, tabulate each integer root only once per radius.
    const U side=t.cutoff;
    Vec counts(side*side);
    for(U x=0;x<side;++x)for(U y=0;y<side;++y)
    for(U z=0;z<side;++z) {
        U s=x*x+y*y+z*z;
        if(s>=side*side)break;
        const U axes=(x>0)+(y>0)+(z>0);
        if(axes>=2)counts[s]+=axes-1;
    }
    for(U s=2;s<side*side;++s)if(counts[s]){
        U lo=0,hi=t.len;
        W sq=W(t.h)*t.h*s;
        while(hi>lo+1){
            U middle=(lo+hi)/2;
            if(W(middle)*middle<=sq)lo=middle;
            else hi=middle;
        }
        U bin=(t.higher && W(lo)*lo!=sq)?hi:lo;
        if(bin<t.len)mult[bin]+=counts[s];
    }
    return mult;
}

Vec integrate(const Parameters &t) {
    U p=t.p, n=t.len, order=t.u==2?64:512;
    const Vec a=independent_weights(t);
    U smallest=1;
    while(smallest<n && !a[smallest])++smallest;
    REQUIRE(smallest<n && a[smallest]==3);
    U degree=(n-1)/smallest;
    REQUIRE(degree+1<order);
    U generator=power(t.root,t.size/order,p);
    Vec z(order),divide(degree+1),output(n);
    z[0]=1;
    for(U j=1;j<order;++j)z[j]=W(z[j-1])*generator%p;
    REQUIRE(z[order/2]==p-1 && W(z[order-1])*generator%p==1);
    for(U k=1;k<=degree;++k)divide[k]=power(k,p-2,p);
    const U norm=power(2*order,p-2,p);
    nmod_poly_t logarithm, series;
    nmod_poly_init2(logarithm,p,n);
    nmod_poly_init2(series,p,n);
    // j=0 contributes zero. Pair opposite j. pi is a singleton.
    for(U j=1;j<=order/2;++j) {
        std::fill(logarithm->coeffs,logarithm->coeffs+n,0);
        _nmod_poly_set_length(logarithm,n);
        for(U k=1;k<=degree;++k) {
            U r=j*k%order;
            U coefficient=(W(1)+z[r]+z[(order-r)%order])*divide[k]%p;
            for(U bin=smallest;bin*k<n;++bin){
                if(!a[bin])continue;
                auto &v=logarithm->coeffs[bin*k];
                v=(v+W(a[bin])*coefficient)%p;
            }
        }
        _nmod_poly_normalise(logarithm);
        nmod_poly_exp_series(series,logarithm,n);
        REQUIRE(nmod_poly_get_coeff_ui(series,0)==1);
        U prefactor=(W(2)*p+2-z[j]-z[order-j])%p;
        prefactor=W(prefactor)*norm%p;
        if(j<order/2)prefactor=2*prefactor%p;
        for(U i=0;i<n;++i)
            output[i]=(output[i]+W(prefactor)*nmod_poly_get_coeff_ui(series,i))%p;
        if(j%16==0)std::fprintf(stderr,"angular pair %u/%u\n",j,order/2);
    }
    nmod_poly_clear(logarithm); nmod_poly_clear(series);
    return output;
}
}
int main(int argc, char **argv) {
    using namespace rankheat;
    Parameters t(argc,argv);
    t.write(integrate(t));
    std::fprintf(stderr,"Angular completed u=1/%u %s p=%u\n",t.u,t.higher?"up":"down",t.p);
    flint_cleanup();
}
