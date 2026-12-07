// Certified value and derivative of the degree-one shorter-period witness on a heat torus.
#include <arb.h>
#include <cstdio>
#include <stdexcept>

constexpr slong P = 160;
struct B {
    arb_t v;
    B(long i=0) {arb_init(v); arb_set_si(v,i);}
    B(const B& a) {arb_init(v); arb_set(v,a.v);}
    B& operator=(const B& a) {arb_set(v,a.v); return *this;}
    ~B(){arb_clear(v);}
};
B operator+(const B&a,const B&b){B r;arb_add(r.v,a.v,b.v,P);return r;}
B operator-(const B&a,const B&b){B r;arb_sub(r.v,a.v,b.v,P);return r;}
B operator*(const B&a,const B&b){B r;arb_mul(r.v,a.v,b.v,P);return r;}
B operator/(const B&a,const B&b){B r;arb_div(r.v,a.v,b.v,P);return r;}
B expb(const B&a){B r;arb_exp(r.v,a.v,P);return r;}
B powb(const B&a,const B&b){B r;arb_pow(r.v,a.v,b.v,P);return r;}
B hull(const B&a,const B&b){B r;arb_union(r.v,a.v,b.v,P);return r;}
bool pos(const B&a){return arb_is_positive(a.v);}
bool neg(const B&a){return arb_is_negative(a.v);}
void print(const B&a){arb_printn(a.v,18,0);}
struct Jet {B val,der;};
Jet operator+(const Jet&a,const Jet&b){return {a.val+b.val,a.der+b.der};}
Jet operator-(const Jet&a,const Jet&b){return {a.val-b.val,a.der-b.der};}
Jet operator*(const Jet&a,const Jet&b){return {a.val*b.val,a.der*b.val+a.val*b.der};}
Jet operator/(const Jet&a,const Jet&b){
    B v=a.val/b.val;return {v,(a.der-v*b.der)/b.val};
}
Jet power(const Jet&a,const B&b){
    B v=powb(a.val,b);return {v,b*v*a.der/a.val};
}
Jet con(const B& b){return {b,B(0)};}

// Both the zeroth and first energy-weighted omitted tails are bounded.
Jet z(const B&t,long k){
    const int last=28;
    B scale=B(k)/B(8),u=t*scale,sum,weighted;
    for(long d=1;d<=last;++d){
        B e=B(d*d-1)/B(2), w=expb(B(0)-u*e);
        sum=sum+w; weighted=weighted+e*w;
    }
    B e=B((last+1)*(last+1)-1)/B(2), w=expb(B(0)-u*e);
    B q=expb(B(0)-u*B(2*last+3)/B(2));
    if(!pos(B(1)-B(2)*q)) throw std::runtime_error("energy tail");
    sum=sum+hull(B(0),w/(B(1)-q));
    weighted=weighted+hull(B(0),e*w/(B(1)-B(2)*q));
    return {sum,B(0)-scale*weighted};
}
struct Model {Jet a,b,c;};
Model model(const B&t,const B&kappa){
    Jet base=z(t,4);
    Jet s1=z(t,3)/power(base,B(3)/B(4));
    Jet s2=z(t,2)/power(base,B(2)/B(4));
    Jet s3=z(t,1)/power(base,B(1)/B(4));
    Jet k=con(kappa);
    return {s2-k*s3,k*s2-s1,con(B(1))-k*s1};
}
Jet optimum(const Model&m){
    return m.c-m.b*m.b/m.a;
}
void check_interval(long low,long high,long den,const B&k,int depth,long&passed){
    Model m=model(hull(B(low)/B(den),B(high)/B(den)),k);
    if(neg(m.a.val)&&pos(m.b.val)&&pos(optimum(m).der)){
        ++passed; return;
    }
    if(depth>=22) throw std::runtime_error("unresolved interval");
    check_interval(2*low,low+high,2*den,k,depth+1,passed);
    check_interval(low+high,2*high,2*den,k,depth+1,passed);
}
int main(){
    B u=expb(B(1)/B(90))-B(1);
    B k=powb(B(1)+powb(u,B(1)/B(2)),B(-1)/B(4));
    if(!neg(powb(z(B(2),4).val,B(-1)/B(4))-k)) return 1;
    if(!pos(B(1)-k*z(B(8),3).val)) return 2;
    long count=0;
    check_interval(2,8,1,k,0,count);
    std::printf("strict concavity, interior maximizer and positive optimal derivative on [2,8], %ld interval cells\n",count);
    const long grid=100000000;
    long left=2*grid,right=8*grid;
    while(right-left>1){
        long mid=(left+right)/2;
        B val=optimum(model(B(mid)/B(grid),k)).val;
        if(pos(val))right=mid;
        else if(neg(val))left=mid;
        else throw std::runtime_error("ambiguous root");
    }
    for(long j:{left,right}){
        Model m=model(B(j)/B(grid),k);
        std::printf("t times 100000000 = %ld, optimized F = ",j);
        print(optimum(m).val); std::printf(", c = ");print(B(0)-m.b.val/m.a.val);std::puts("");
    }
    long ideal_left=2*grid,ideal_right=5*grid;
    while(ideal_right-ideal_left>1){
        long mid=(ideal_left+ideal_right)/2;
        B residual=z(B(mid)/B(grid),4).val-B(1)-powb(u,B(1)/B(2));
        if(pos(residual))ideal_left=mid;
        else if(neg(residual))ideal_right=mid;
        else throw std::runtime_error("ambiguous ideal floor");
    }
    std::printf("exact-root upper-tail step threshold times 100000000 = %ld %ld\n",ideal_left,ideal_right);
    B c=B(1)/B(4);
    Model at5=model(B(5),k);
    B margin=at5.c.val+B(2)*c*at5.b.val+c*c*at5.a.val;
    B errorfactor=B(2)*c+k+c*c+B(2)*k*c+k*c*c;
    std::printf("at t=5, c=1/4, F = ");print(margin);
    std::printf(", margin / sum absolute coefficients = ");print(margin/errorfactor);std::puts("");
}
