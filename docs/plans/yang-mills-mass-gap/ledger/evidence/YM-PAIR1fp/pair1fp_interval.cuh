#pragma once
#include <math_constants.h>
// Directed binary64 arithmetic for the normalized serialized H field/proposal.
// Include after the frozen GLUE6r quaternion and bounded tilt primitives.
namespace pf {
constexpr double Eps = 0x1p-30;
struct B { double lo, hi; };
struct V { B q[4]; };
__device__ inline B exact(double x) { return {x,x}; }
__device__ inline B invalid() { return {-CUDART_INF,CUDART_INF}; }
__device__ inline bool ok(B x) { return isfinite(x.lo)&&isfinite(x.hi)&&x.lo<=x.hi; }
__device__ inline B add(B a,B b) { return {__dadd_rd(a.lo,b.lo),__dadd_ru(a.hi,b.hi)}; }
__device__ inline B neg(B a) { return {-a.hi,-a.lo}; }
__device__ inline B sub(B a,B b) { return add(a,neg(b)); }
__device__ inline B mul(B a,B b) {
    double l=fmin(fmin(__dmul_rd(a.lo,b.lo),__dmul_rd(a.lo,b.hi)),
                  fmin(__dmul_rd(a.hi,b.lo),__dmul_rd(a.hi,b.hi)));
    double h=fmax(fmax(__dmul_ru(a.lo,b.lo),__dmul_ru(a.lo,b.hi)),
                  fmax(__dmul_ru(a.hi,b.lo),__dmul_ru(a.hi,b.hi)));
    return {l,h};
}
__device__ inline B divp(B a,B b) {
    if (!(b.lo>0.0) || !ok(a) || !ok(b)) return invalid();
    return mul(a,B{__ddiv_rd(1.0,b.hi),__ddiv_ru(1.0,b.lo)});
}
__device__ inline B square(B a) {
    double hi=fmax(__dmul_ru(a.lo,a.lo),__dmul_ru(a.hi,a.hi));
    double lo=(a.lo<=0.0 && a.hi>=0.0)?0.0:
        fmin(__dmul_rd(a.lo,a.lo),__dmul_rd(a.hi,a.hi));
    return {lo,hi};
}
__device__ inline B root(B a) {
    if (!ok(a) || a.hi<0.0) return invalid();
    return {__dsqrt_rd(fmax(a.lo,0.0)),__dsqrt_ru(a.hi)};
}
__device__ inline B rational(double a,double b) { return divp(exact(a),exact(b)); }
__device__ inline double width(B x) { return __dsub_ru(x.hi,x.lo); }
__device__ inline V iv(Q x) { return {{exact(x.a0),exact(x.a1),exact(x.a2),exact(x.a3)}}; }
__device__ inline V zero() { return iv(Q{0,0,0,0}); }
__device__ inline bool ok(V x) { for (int j=0;j<4;++j) if(!ok(x.q[j])) return false; return true; }
__device__ inline V plus(V x,V y) { for(int j=0;j<4;++j)x.q[j]=add(x.q[j],y.q[j]);return x; }
__device__ inline V minus(V x,V y) { for(int j=0;j<4;++j)x.q[j]=sub(x.q[j],y.q[j]);return x; }
__device__ inline V scale(V x,B b) { for(int j=0;j<4;++j)x.q[j]=mul(x.q[j],b);return x; }
__device__ inline V divide(V x,B b) { for(int j=0;j<4;++j)x.q[j]=divp(x.q[j],b);return x; }
__device__ inline B dot(V x,V y) {
    B s=exact(0); for(int j=0;j<4;++j)s=add(s,mul(x.q[j],y.q[j]));return s;
}
__device__ inline B norm2(V x) {
    B s=exact(0); for(int j=0;j<4;++j)s=add(s,square(x.q[j]));return s;
}
__device__ inline V unit(Q x) { V q=iv(x);return divide(q,root(norm2(q))); }
__device__ inline V conj(V x) { for(int j=1;j<4;++j)x.q[j]=neg(x.q[j]);return x; }
// Native Pauli negative-cross product, matching the frozen GLUE3 header.
__device__ inline V product(V x,V y) {
    B a=x.q[0],b=x.q[1],c=x.q[2],d=x.q[3];
    B e=y.q[0],f=y.q[1],g=y.q[2],h=y.q[3];
    return {{
        sub(sub(sub(mul(a,e),mul(b,f)),mul(c,g)),mul(d,h)),
        add(sub(add(mul(a,f),mul(e,b)),mul(c,h)),mul(d,g)),
        add(sub(add(mul(a,g),mul(e,c)),mul(d,f)),mul(b,h)),
        add(sub(add(mul(a,h),mul(e,d)),mul(b,g)),mul(c,f))
    }};
}
__device__ inline V rotate(V l,V r,V x) { return product(product(l,x),conj(r)); }
__device__ inline V rotate_t(V l,V r,V x) { return product(product(conj(l),x),r); }
__device__ inline double midpoint(B a) { return a.lo+(a.hi-a.lo)*0.5; }
__device__ inline Q midpoint(V a) {
    return {midpoint(a.q[0]),midpoint(a.q[1]),midpoint(a.q[2]),midpoint(a.q[3])};
}
__device__ inline double error_bound(V a,Q q) {
    double z[4]={q.a0,q.a1,q.a2,q.a3}, sum=0;
    if(!ok(a)) return CUDART_INF;
    for(int j=0;j<4;++j){
        double e=fmax(__dsub_ru(z[j],a.q[j].lo),__dsub_ru(a.q[j].hi,z[j]));
        sum=__dadd_ru(sum,e);
    }
    return sum;
}

// Positive series for Z with an explicit geometric tail.
__device__ inline B z_series(B w) {
    if(!ok(w)||w.hi<0.0||w.hi>52.0) return invalid();
    w.lo=fmax(w.lo,0.0);
    B term=exact(1),sum=exact(1);
    for(int k=1;k<=64;++k) {
        term=divp(mul(term,w),exact(double(k*(k+1))));
        sum=add(sum,term);
    }
    B first=divp(mul(term,w),exact(65.0*66.0));
    B rho=divp(w,exact(66.0*67.0));
    if(!(rho.hi<1.0))return invalid();
    B tail=divp(first,sub(exact(1),rho));
    return {sum.lo,__dadd_ru(sum.hi,tail.hi)};
}
// log on [1,2] via degree 65 atanh series and geometric remainder.
__device__ inline B log_unit(double x) {
    if(!(x>=1.0&&x<=2.0))return invalid();
    B z=divp(sub(exact(x),exact(1)),add(exact(x),exact(1)));
    B z2=square(z), power=z, sum=z;
    for(int k=1;k<=32;++k){
        power=mul(power,z2);
        sum=add(sum,divp(power,exact(double(2*k+1))));
    }
    B first=mul(power,z2);
    B tail=divp(first,mul(exact(67),sub(exact(1),z2)));
    return {__dmul_rd(2.0,sum.lo),__dmul_ru(2.0,__dadd_ru(sum.hi,tail.hi))};
}
__device__ inline B log_point(double x) {
    if(!isfinite(x)||x<=0.0)return invalid();
    int e=0; double r=frexp(x,&e)*2.0;
    B l=log_unit(r),l2=log_unit(2.0);
    return add(l,mul(exact(double(e-1)),l2));
}
__device__ inline B log_bound(B x) {
    if(!ok(x)||x.lo<=0.0)return invalid();
    B a=log_point(x.lo),b=log_point(x.hi);
    return {a.lo,b.hi};
}
__device__ inline B logz(B squared_radius,double &max_width) {
    B z=z_series(mul(squared_radius,exact(0.25)));
    B l=log_bound(z);
    max_width=fmax(max_width,width(l));
    return l;
}

struct Data { V b3,b4,b5,L3,R3,L4,R4; B beta; };
struct EndChord { B c; V slope; };
struct Envelope { V field; Q represented; B c3,c5; double error; bool valid; };
__device__ inline EndChord chord(V b,V l,V r,B beta,bool left,double &max_width) {
    B d=root(norm2(b));
    if(!ok(d))return {invalid(),zero()};
    B hplus=logz(square(add(d,beta)),max_width);
    B hminus=logz(square(sub(d,beta)),max_width);
    B c=mul(add(hplus,hminus),exact(0.5));
    B slope=mul(sub(hplus,hminus),exact(0.5));
    slope.lo=fmax(0.0,slope.lo);
    slope.hi=fmin(slope.hi,fmin(d.hi,beta.hi));
    if(!ok(slope)||!ok(c))return {invalid(),zero()};
    // The slope magnitude is <= D. Charge the omitted tiny vector
    // to the field enclosure instead of dividing near zero.
    if(d.hi<=Eps/16.0) {
        B small{-d.hi,d.hi};
        return {c,{{small,small,small,small}}};
    }
    if(d.lo<=0.0)return {invalid(),zero()};
    V moved=left?rotate_t(l,r,b):rotate(l,r,b);
    return {c,scale(moved,divp(slope,d))};
}
__device__ inline Envelope prepare(Data d,double &max_width) {
    EndChord a=chord(d.b3,d.L3,d.R3,d.beta,true,max_width);
    EndChord b=chord(d.b5,d.L4,d.R4,d.beta,false,max_width);
    V field=plus(plus(d.b4,a.slope),b.slope);
    Q represented=midpoint(field);
    double err=error_bound(field,represented);
    bool valid=ok(field)&&ok(a.c)&&ok(b.c)&&err<=Eps;
    return {field,represented,a.c,b.c,err,valid};
}
__device__ inline V f3(Data d,V y) { return plus(d.b3,scale(rotate(d.L3,d.R3,y),d.beta)); }
__device__ inline V f5(Data d,V y) { return plus(d.b5,scale(rotate_t(d.L4,d.R4,y),d.beta)); }
__device__ inline B middle_log(Data d,Envelope e,V y,double &max_width) {
    B a=logz(norm2(f3(d,y)),max_width);
    B b=logz(norm2(f5(d,y)),max_width);
    B residual=sub(add(add(dot(d.b4,y),a),b),dot(iv(e.represented),y));
    residual=sub(sub(residual,e.c3),e.c5);
    return sub(residual,add(rational(21,25),exact(Eps)));
}
// Return 1 accept, -1 reject, 0 cannot decide using certified intervals.
__device__ inline int separated(B threshold,B logu) {
    if(!ok(threshold)||!ok(logu))return 0;
    if(logu.hi<threshold.lo)return 1;
    if(logu.lo>threshold.hi)return -1;
    return 0;
}
__device__ inline int decide(B threshold,Stream &rng) {
    // The frozen Philox returns a represented open binary64 uniform.
    // Do not silently choose a side when exact interval order overlaps.
    if(!ok(threshold)||threshold.lo>0.0)return 0;
    return separated(threshold,log_point(next_open01(rng)));
}

struct HStat {
    uint32_t mid_attempt,endpoint_attempt,endpoint_max,vmf_max,ambiguous,failed;
    uint32_t left_attempt,right_attempt;
    double field_error,logz_width;
};
struct Triple { Q x,y,z; HStat stat; };
__device__ inline bool finite_unit(Q q) {
    double n=qnorm_sq(q);return isfinite(n)&&fabs(n-1.0)<1e-12;
}
__device__ inline Q proposal(Q field,uint64_t seed,uint32_t attempt,uint32_t link,
                             uint32_t replica,HStat &stat) {
    Stream rng;stream_init(rng,seed,attempt,link,replica);
    Counters c{};Q q=vmf(field,rng,c);
    stat.vmf_max=max(stat.vmf_max,c.max_attempts);
    if(c.failed||!finite_unit(q))stat.failed=1;
    return q;
}
__device__ inline Q correct_endpoint(V field,uint64_t seed,uint32_t link,uint32_t replica,
                                      HStat &stat,uint32_t &side_attempt) {
    Q represented=midpoint(field);
    double err=error_bound(field,represented);
    stat.field_error=fmax(stat.field_error,err);
    if(!(err<=Eps)){stat.failed=1;return Q{1,0,0,0};}
    V discrepancy=minus(field,iv(represented));
    for(uint32_t n=1;n<=8;++n){
        ++stat.endpoint_attempt;side_attempt=n;stat.endpoint_max=max(stat.endpoint_max,n);
        Q x=proposal(represented,seed,n,link,replica,stat);
        if(stat.failed)return x;
        B threshold=sub(dot(discrepancy,unit(x)),exact(Eps));
        Stream rng;stream_init(rng,seed+1,n,link,replica);
        int decision=decide(threshold,rng);
        if(decision>0)return x;
        if(decision==0){stat.ambiguous=1;stat.failed=1;return x;}
    }
    stat.failed=1;return Q{1,0,0,0};
}
__device__ inline Triple draw(Data d,uint64_t seed,uint32_t xlink,uint32_t ylink,
                              uint32_t zlink,uint32_t replica,bool haar) {
    Triple out{};HStat &stat=out.stat;
    if(haar) {
        stat.mid_attempt=1;stat.endpoint_attempt=2;stat.endpoint_max=1;
        stat.left_attempt=stat.right_attempt=1;
        out.y=proposal(Q{0,0,0,0},seed+10,1,ylink,replica,stat);
        out.x=proposal(Q{0,0,0,0},seed+12,1,xlink,replica,stat);
        out.z=proposal(Q{0,0,0,0},seed+14,1,zlink,replica,stat);
        return out;
    }
    Envelope e=prepare(d,stat.logz_width);
    stat.field_error=e.error;
    if(!e.valid){stat.failed=1;return out;}
    bool accepted=false;
    for(uint32_t n=1;n<=128;++n) {
        stat.mid_attempt=n;
        Q y=proposal(e.represented,seed+10,n,ylink,replica,stat);
        if(stat.failed)return out;
        B threshold=middle_log(d,e,unit(y),stat.logz_width);
        Stream rng;stream_init(rng,seed+11,n,ylink,replica);
        int decision=decide(threshold,rng);
        if(decision==0){stat.ambiguous=1;stat.failed=1;return out;}
        if(decision>0){out.y=y;accepted=true;break;}
    }
    if(!accepted){stat.failed=1;return out;}
    V y=unit(out.y);
    out.x=correct_endpoint(f3(d,y),seed+12,xlink,replica,stat,stat.left_attempt);
    if(stat.failed)return out;
    out.z=correct_endpoint(f5(d,y),seed+14,zlink,replica,stat,stat.right_attempt);
    return out;
}
// Independent-site proposal (old method 10), used only for the
// synthetic tilted comparison. Its fields are exactly represented.
__device__ inline Triple direct(Data d,uint64_t seed,uint32_t replica) {
    Triple out{};HStat &stat=out.stat;
    for(uint32_t n=1;n<=(1u<<20);++n) {
        stat.mid_attempt=n;
        out.x=proposal(midpoint(d.b3),seed+10,n,1,replica,stat);
        out.y=proposal(midpoint(d.b4),seed+12,n,2,replica,stat);
        out.z=proposal(midpoint(d.b5),seed+14,n,3,replica,stat);
        if(stat.failed)return out;
        V x=unit(out.x),y=unit(out.y),z=unit(out.z);
        B p=dot(x,rotate(d.L3,d.R3,y));
        B q=dot(y,rotate(d.L4,d.R4,z));
        B threshold=mul(d.beta,sub(add(p,q),exact(2)));
        Stream rng;stream_init(rng,seed+11,n,2,replica);
        int decision=decide(threshold,rng);
        if(decision==0){stat.ambiguous=1;stat.failed=1;return out;}
        if(decision>0)return out;
    }
    stat.failed=1;return out;
}
} // namespace pf
