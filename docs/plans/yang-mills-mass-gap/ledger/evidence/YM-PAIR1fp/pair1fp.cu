// PAIR1fp auxiliary finite Wilson conditional-fork pilot.
// Frozen GLUE6r single-link tilt, path, geometry and allocation primitives.
#define main glue6r_unused_main
#include "../YM-GLUE6r/coupling.cu"
#undef main
#include "pair1fp_interval.cuh"
#include <chrono>
#include <numeric>

namespace pilot {
constexpr int T=8,L=4,Spatial=64,Sites=T*Spatial,Links=4*Sites;
constexpr int Roles=10,Columns=32;
constexpr uint64_t Seed=7326123400ull;
constexpr double Beta=11949.0/5000.0;
constexpr int Roots=64;

enum Mask { All, Backward, CutC };
struct Column {
    Event row[3];
    uint32_t L3,R3,L4,R4;
};
struct GeometryP {
    std::array<std::array<std::vector<Event>,8>,3> events;
    std::array<Column,Columns> columns;
    std::array<int,Spatial> color;
};

int wrap(int a,int n) { return (a%n+n)%n; }
uint32_t id(Link a) {
    return uint32_t(4*(wrap(a[0],T)*Spatial+wrap(a[1],L)*16+
        wrap(a[2],L)*4+wrap(a[3],L))+a[4]);
}
Link key(uint32_t i) {
    int mu=i%4,s=i/4,t=s/Spatial,v=s%Spatial;
    return {t,v/16,(v/4)%4,v%4,mu};
}
__host__ __device__ bool free_link(int mask,uint32_t id) {
    int t=id/(4*Spatial),mu=id%4;
    if(mask==All)return true;
    if(mask==Backward)return mu==0?t<=2:(t==1||t==2);
    return mu==0||t!=0;
}
__host__ __device__ bool s_pin(uint32_t id) {
    int t=id/(4*Spatial);return id%4!=0&&(t==0||t==3);
}
Event event_at(uint32_t target) {
    Event e{};e.target=target;
    auto paths=expected_staples(key(target));
    for(int j=0;j<18;++j)e.staple[j]=id(paths[j]);
    return e;
}
GeometryP geometry() {
    GeometryP g{};
    for(uint32_t k=0;k<Links;++k) {
        Link a=key(k);Event e=event_at(k);
        int stage=2*a[4]+parity(a);
        for(int j=0;j<18;++j)
            require(!active(key(e.staple[j]),stage),"same-stage interaction");
        for(int m=0;m<3;++m)if(free_link(m,k)) {
            if(m==Backward)
                for(auto j:e.staple)
                    require(free_link(Backward,j)||s_pin(j),"backward staple outside bridge");
            g.events[m][stage].push_back(e);
        }
    }
    const int expected[3]={Links,576,1856};
    for(int m=0;m<3;++m) {
        size_t n=0;for(auto &stage:g.events[m])n+=stage.size();
        require(n==size_t(expected[m]),"mask link count");
    }
    g.color.fill(-1);int c=0;
    for(int v=0;v<Spatial;++v) {
        Link a=key(4*v+1);
        if((a[1]+a[2]+a[3])%2)continue;
        require(c<Columns,"color count");
        g.color[v]=c;
        Column &z=g.columns[c++];
        for(int j=0;j<3;++j) {
            Link x=a;x[0]=3+j;
            z.row[j]=event_at(id(x));
        }
        Link x=a;x[0]=3;x[4]=0;Link h=shifted(x,1,1,0);
        z.L3=id(x);z.R3=id(h);
        x[0]=4;h[0]=4;z.L4=id(x);z.R4=id(h);
    }
    require(c==Columns,"color completeness");
    // Each active plaquette involving an H-free link is either a single
    // fixed staple or a same-column adjacent temporal pair.
    std::array<int,Links> owner;owner.fill(-1);
    for(int j=0;j<Columns;++j)
        for(auto e:g.columns[j].row)owner[e.target]=j;
    for(int cidx=0;cidx<Columns;++cidx)
        for(int t=0;t<3;++t) {
            auto e=g.columns[cidx].row[t];
            for(int p=0;p<6;++p) {
                int count=0;
                for(int j=0;j<3;++j) {
                    int o=owner[e.staple[3*p+j]];
                    if(o>=0){require(o==cidx,"cross-column square");++count;}
                }
                int expected_count=(p==0&&t<2)||(p==1&&t>0)?1:0;
                require(count==expected_count,"wrong active square inventory");
            }
        }
    return g;
}
void write_geometry(const GeometryP &g,const char *events,const char *columns) {
    File out(events),col(columns);
    fprintf(out.p,"mask,stage,target");
    for(int j=0;j<18;++j)fprintf(out.p,",s%d",j);
    fputc('\n',out.p);
    const char *names[]={"outer","S","C"};
    for(int m=0;m<3;++m)for(int s=0;s<8;++s)
        for(auto e:g.events[m][s]) {
            fprintf(out.p,"%s,%d,%u",names[m],s,e.target);
            for(auto j:e.staple)fprintf(out.p,",%u",j);
            fputc('\n',out.p);
        }
    fprintf(col.p,"column,t3,t4,t5,L3,R3,L4,R4\n");
    for(int c=0;c<Columns;++c) {
        auto z=g.columns[c];
        fprintf(col.p,"%d,%u,%u,%u,%u,%u,%u,%u\n",c,z.row[0].target,z.row[1].target,
                z.row[2].target,z.L3,z.R3,z.L4,z.R4);
    }
    out.flush();col.flush();
}
struct MaskDevice {
    Device<Event> data;
    std::array<size_t,9> offset{};
    explicit MaskDevice(const std::array<std::vector<Event>,8>& stages,int count):data(count) {
        std::vector<Event> flat;
        for(int s=0;s<8;++s) {
            offset[s]=flat.size();flat.insert(flat.end(),stages[s].begin(),stages[s].end());
        }
        offset[8]=flat.size();require(flat.size()==size_t(count),"device mask size");
        data.push(flat.data(),flat.size());
    }
    size_t count(int stage)const {return offset[stage+1]-offset[stage];}
    Event *stage(int s)const{return data.p+offset[s];}
};
__device__ bool same_bits(Q a,Q b) {
    return __double_as_longlong(a.a0)==__double_as_longlong(b.a0)&&
           __double_as_longlong(a.a1)==__double_as_longlong(b.a1)&&
           __double_as_longlong(a.a2)==__double_as_longlong(b.a2)&&
           __double_as_longlong(a.a3)==__double_as_longlong(b.a3);
}
__device__ void check_draw(Q q,Counters s,uint32_t *status) {
    atomicMax(status+1,s.max_attempts);
    if(s.failed||!pf::finite_unit(q))atomicOr(status,1u);
}
__global__ void init_outer(Q *states,int nr,bool all_haar,uint64_t seed,uint32_t *status) {
    size_t k=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(k>=size_t(nr)*Links)return;
    uint32_t r=k/Links,l=k%Links;Q q{1,0,0,0};
    if(all_haar||r>=2) {
        Stream rng;stream_init(rng,seed,0,l,r);
        Counters stats{};q=bounded_haar(rng,stats);check_draw(q,stats,status);
    }
    states[k]=q;
}
__global__ void outer_stage(Q *states,int nr,const Event *events,uint32_t n,
                            double beta,uint64_t seed,uint32_t sweep,uint32_t *status) {
    size_t k=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(k>=size_t(nr)*n)return;
    uint32_t r=k/n;Event e=events[k%n];Q *state=states+size_t(r)*Links;
    Stream rng;stream_init(rng,seed,sweep,e.target,r);
    Counters stats{};Q q=vmf(qscale(path_sum(state,e),beta),rng,stats);
    check_draw(q,stats,status);state[e.target]=q;
}
__device__ pf::B beta_exact(bool haar) {
    return haar?pf::exact(0):pf::rational(11949,5000);
}
__device__ pf::V fixed_field(const Q *state,Event e,int row,pf::B beta) {
    pf::V sum=pf::zero();
    for(int j=0;j<6;++j) {
        if((j==0&&row<2)||(j==1&&row>0))continue;
        auto s=e.staple+3*j;
        pf::V a=pf::unit(state[s[0]]),b=pf::unit(state[s[1]]),c=pf::unit(state[s[2]]);
        pf::V path=j%2==0?pf::product(pf::product(a,b),pf::conj(c)):
                          pf::product(pf::product(pf::conj(a),b),c);
        sum=pf::plus(sum,path);
    }
    return pf::scale(sum,beta);
}
__global__ void redraw_h(const Q *roots,int nr,const Column *columns,pf::Triple *out,
                         bool haar,uint64_t seed,uint32_t *status) {
    size_t k=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(k>=size_t(nr)*Columns)return;
    uint32_t r=k/Columns,c=k%Columns;const Q *state=roots+size_t(r)*Links;
    Column col=columns[c];
    pf::Data d{};
    if(!haar) {
        d.beta=beta_exact(false);
        d.b3=fixed_field(state,col.row[0],0,d.beta);
        d.b4=fixed_field(state,col.row[1],1,d.beta);
        d.b5=fixed_field(state,col.row[2],2,d.beta);
        d.L3=pf::unit(state[col.L3]);d.R3=pf::unit(state[col.R3]);
        d.L4=pf::unit(state[col.L4]);d.R4=pf::unit(state[col.R4]);
    }
    pf::Triple sample=pf::draw(d,seed,col.row[0].target,col.row[1].target,
                               col.row[2].target,r,haar);
    if(!pf::finite_unit(sample.x)||!pf::finite_unit(sample.y)||!pf::finite_unit(sample.z))
        sample.stat.failed=1;
    out[k]=sample;
    atomicMax(status+1,sample.stat.vmf_max);
    if(sample.stat.failed||sample.stat.ambiguous)atomicOr(status,2u);
}
__device__ Q initial_fork(const Q *root,const pf::Triple *h,const int *color,
                           int role,uint32_t link) {
    Q identity{1,0,0,0};
    if(role<6) {
        if(free_link(Backward,link))return role<2?root[link]:identity;
        if(!s_pin(link))return identity;
        int spatial=(link/4)%Spatial,t=link/(4*Spatial);
        if(role>=4&&t==3&&link%4==1&&color[spatial]>=0)
            return h[color[spatial]].x;
        return root[link];
    }
    if(free_link(CutC,link)&&role>=8)return identity;
    return root[link];
}
__global__ void setup_forks(const Q *roots,const pf::Triple *h,const int *color,Q *out,int nr) {
    size_t k=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(k>=size_t(Roles)*nr*Links)return;
    uint32_t link=k%Links;size_t copy=k/Links;
    int r=copy%nr,role=copy/nr;
    out[k]=initial_fork(roots+size_t(r)*Links,h+size_t(r)*Columns,color,role,link);
}
__global__ void fork_stage(Q *forks,int nr,int role_base,int role_count,
                           const Event *events,uint32_t n,double beta,uint64_t seed,
                           uint32_t sweep,uint32_t *status) {
    size_t k=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(k>=size_t(role_count)*nr*n)return;
    Event e=events[k%n];size_t copy=k/n;
    int r=copy%nr,role=role_base+copy/nr;
    Q *state=forks+(size_t(role)*nr+r)*Links;
    Stream rng;stream_init(rng,seed+100+role,sweep,e.target,r);
    Counters stats{};Q q=vmf(qscale(path_sum(state,e),beta),rng,stats);
    check_draw(q,stats,status);state[e.target]=q;
}
__global__ void check_pins(const Q *roots,const pf::Triple *h,const int *color,
                            const Q *forks,int nr,uint32_t *status) {
    size_t k=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(k>=size_t(Roles)*nr*Links)return;
    uint32_t link=k%Links;size_t copy=k/Links;
    int r=copy%nr,role=copy/nr;
    if(free_link(role<6?Backward:CutC,link))return;
    Q expected=initial_fork(roots+size_t(r)*Links,h+size_t(r)*Columns,color,role,link);
    if(!same_bits(expected,forks[k]))atomicOr(status,4u);
}
__device__ uint32_t shifted_link(uint32_t site,int direction,int step,int out_dir) {
    int t=site/Spatial,v=site%Spatial;
    int a[4]={t,v/16,(v/4)%4,v%4};
    int n=direction==0?T:L;
    a[direction]=(a[direction]+step+n)%n;
    return 4*(a[0]*Spatial+a[1]*16+a[2]*4+a[3])+out_dir;
}
__device__ double plaquette(const Q *state,uint32_t site,int mu,int nu) {
    Q a=state[4*site+mu],b=state[shifted_link(site,mu,1,nu)];
    Q c=state[shifted_link(site,nu,1,mu)],d=state[4*site+nu];
    Q p=qmul(qmul(qmul(a,b),qconj(c)),qconj(d));
    return p.a0/sqrt(qnorm_sq(p));
}
__global__ void observe_root(const Q *roots,int nr,double *u,double *plaq,uint32_t *status) {
    int r=blockIdx.x*blockDim.x+threadIdx.x;if(r>=nr)return;
    const Q *state=roots+size_t(r)*Links;
    u[r]=plaquette(state,2*Spatial,1,2);
    double total=0;
    for(uint32_t s=0;s<Sites;++s)for(int mu=0;mu<4;++mu)
        for(int nu=mu+1;nu<4;++nu)total+=plaquette(state,s,mu,nu);
    plaq[r]=total/(6.0*Sites);
    if(!isfinite(u[r])||fabs(u[r])>1||!isfinite(plaq[r])||fabs(plaq[r])>1)atomicOr(status,8u);
}
__global__ void observe_forks(const Q *forks,int nr,double *u,uint32_t *status) {
    size_t k=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(k>=size_t(Roles)*nr)return;
    u[k]=plaquette(forks+k*Links,2*Spatial,1,2);
    if(!isfinite(u[k])||fabs(u[k])>1)atomicOr(status,8u);
}

using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point begin){return std::chrono::duration<double>(Clock::now()-begin).count();}
void check_status(Device<uint32_t> &status,const char *step) {
    check(cudaGetLastError());uint32_t h[2]{};status.pull(h,2);
    if(h[0]){
        fprintf(stderr,"failure %s flags=%u vmf_max=%u\n",step,h[0],h[1]);
        throw std::runtime_error(step);
    }
}
void report_status(Device<uint32_t> &status) {
    uint32_t h[2]{};status.pull(h,2);
    fprintf(stderr,"tilt_max_attempts=%u failure_flags=%u\n",h[1],h[0]);
}
void sweep_outer(Q *state,int nr,MaskDevice &mask,double beta,uint64_t seed,
                 uint32_t sweep,Device<uint32_t> &status) {
    for(int s=0;s<8;++s) {
        uint32_t n=mask.count(s);if(!n)continue;
        outer_stage<<<blocks(size_t(nr)*n),Threads>>>(state,nr,mask.stage(s),n,beta,seed,sweep,status.p);
        check(cudaGetLastError());
    }
    check_status(status,"outer heat-bath sweep");
}
void sweep_forks(Q *forks,int nr,MaskDevice &s_mask,MaskDevice &c_mask,
                 double beta,uint64_t seed,uint32_t sweep,Device<uint32_t> &status) {
    for(int s=0;s<8;++s) {
        uint32_t n=s_mask.count(s);
        if(n)fork_stage<<<blocks(size_t(6)*nr*n),Threads>>>(forks,nr,0,6,s_mask.stage(s),n,
                                                         beta,seed,sweep,status.p);
        check(cudaGetLastError());
        n=c_mask.count(s);
        if(n)fork_stage<<<blocks(size_t(4)*nr*n),Threads>>>(forks,nr,6,4,c_mask.stage(s),n,
                                                         beta,seed,sweep,status.p);
        check(cudaGetLastError());
    }
}
struct RootH {
    uint32_t middle=0,midmax=0,end=0,endmax=0,vmf=0,ambiguous=0,failed=0;
    double error=0,width=0;
};
RootH accumulate_h(const std::vector<pf::Triple> &h,int r) {
    RootH a{};
    for(int k=0;k<Columns;++k) {
        auto s=h[size_t(r)*Columns+k].stat;
        require(s.endpoint_attempt==s.left_attempt+s.right_attempt &&
                s.endpoint_max==std::max(s.left_attempt,s.right_attempt),"H endpoint attempt accounting");
        a.middle+=s.mid_attempt;a.midmax=std::max(a.midmax,s.mid_attempt);
        a.end+=s.endpoint_attempt;a.endmax=std::max(a.endmax,s.endpoint_max);
        a.vmf=std::max(a.vmf,s.vmf_max);a.ambiguous|=s.ambiguous;a.failed|=s.failed;
        a.error=std::max(a.error,s.field_error);a.width=std::max(a.width,s.logz_width);
    }
    require(a.middle>=32&&a.middle<=4096&&a.end>=64&&a.end<=512&&
            a.midmax>=1&&a.midmax<=128&&a.endmax>=1&&a.endmax<=8&&
            a.vmf>=1&&a.vmf<=4096&&a.ambiguous==0&&a.failed==0&&
            std::isfinite(a.error)&&a.error>=0&&a.error<=pf::Eps&&
            std::isfinite(a.width)&&a.width>=0,"H root summary");
    return a;
}
void write_header(File &out) {
    fprintf(out.p,"cell,chain,root,checkpoint,u,S_eq0,S_eq1,S_reset00,S_reset01,S_reset10,S_reset11,C_eq0,C_eq1,C_reset0,C_reset1,H_middle_attempts,H_middle_max,H_endpoint_attempts,H_endpoint_max,H_vmf_max,H_ambiguous,H_cap_fail,outer_plaquette,H_field_error_max,H_logZ_width_max\n");
    out.flush();
}
void write_rows(File &out,const std::string &cell,int nr,int checkpoint,
                const std::vector<double> &u,const std::vector<double> &plaq,
                const std::vector<double> &f,const std::vector<RootH> &stats) {
    int per=nr/4;
    for(int r=0;r<nr;++r) {
        fprintf(out.p,"%s,%d,%d,%d,%.17g",cell.c_str(),r/per,r%per,checkpoint,u[r]);
        for(int role=0;role<Roles;++role)fprintf(out.p,",%.17g",f[size_t(role)*nr+r]);
        RootH h=stats[r];
        fprintf(out.p,",%u,%u,%u,%u,%u,%u,%u,%.17g,%.17g,%.17g\n",
                h.middle,h.midmax,h.end,h.endmax,h.vmf,h.ambiguous,h.failed,
                plaq[r],h.error,h.width);
    }
    out.flush();
}
void cell(const std::string &name,const char *path,const GeometryP &g) {
    bool haar=name=="haar",timing=name=="timing";
    require(haar||timing||name=="benchmark","unknown cell");
    int nr=timing?4:Roots,per=nr/4;
    uint64_t seed=Seed+(haar?1000:timing?2000:3000);
    double beta=haar?0.0:Beta;
    size_t bytes=sizeof(Q)*(size_t(nr)*Links+4*Links+size_t(Roles)*nr*Links)+
        sizeof(Event)*(Links+576+1856)+sizeof(Column)*Columns+sizeof(int)*Spatial+
        sizeof(pf::Triple)*nr*Columns+sizeof(double)*nr*(Roles+2)+2*sizeof(uint32_t);
    require(bytes<=DeviceCap,"explicit device allocation cap");
    fprintf(stderr,"cell=%s roots=%d explicit_bytes=%zu\n",name.c_str(),nr,bytes);
    File out(path);write_header(out);
    MaskDevice outer_mask(g.events[All],Links),s_mask(g.events[Backward],576),c_mask(g.events[CutC],1856);
    Device<Q> roots(size_t(nr)*Links),outer(4*Links),forks(size_t(Roles)*nr*Links);
    Device<Column> columns(Columns);columns.push(g.columns.data(),Columns);
    Device<int> color(Spatial);color.push(g.color.data(),Spatial);
    Device<pf::Triple> h(size_t(nr)*Columns);
    Device<double> obs(nr),plaq_d(nr),fork_values(size_t(nr)*Roles);
    Device<uint32_t> status(2);uint32_t zeros[2]={0,0};status.push(zeros,2);
    auto start=Clock::now();
    if(haar){
        init_outer<<<blocks(size_t(nr)*Links),Threads>>>(roots.p,nr,true,seed+1,status.p);
        check_status(status,"Haar outer initialization");
    }else{
        init_outer<<<blocks(4*Links),Threads>>>(outer.p,4,false,seed+1,status.p);
        check_status(status,"outer initialization");
        uint32_t sweep=0;
        for(int i=0;i<256;++i)sweep_outer(outer.p,4,outer_mask,beta,seed+2,++sweep,status);
        for(int k=0;k<per;++k){
            for(int i=0;i<32;++i)sweep_outer(outer.p,4,outer_mask,beta,seed+2,++sweep,status);
            for(int c=0;c<4;++c)check(cudaMemcpy(roots.p+size_t(c*per+k)*Links,
                         outer.p+size_t(c)*Links,Links*sizeof(Q),cudaMemcpyDeviceToDevice));
        }
    }
    observe_root<<<blocks(nr),Threads>>>(roots.p,nr,obs.p,plaq_d.p,status.p);
    check_status(status,"root observable");
    std::vector<double> u(nr),plaq(nr),f(size_t(nr)*Roles);
    obs.pull(u.data(),u.size());plaq_d.pull(plaq.data(),plaq.size());
    double outer_time=elapsed(start);
    fprintf(stderr,"outer_seconds=%.9f\n",outer_time);
    start=Clock::now();
    redraw_h<<<blocks(size_t(nr)*Columns),Threads>>>(roots.p,nr,columns.p,h.p,haar,seed,status.p);
    // Pull completed status records even on a failed H row; keep
    // explicit diagnostics rather than silently discard a column.
    check(cudaGetLastError());
    std::vector<pf::Triple> h_raw(size_t(nr)*Columns);
    h.pull(h_raw.data(),h_raw.size());
    std::string h_path=std::string(path)+".hcolumns.csv";
    File h_file(h_path.c_str());
    fprintf(h_file.p,"cell,chain,root,column,middle_attempts,left_attempts,right_attempts,vmf_max,ambiguous,failed,field_error,logZ_width\n");
    for(int r=0;r<nr;++r)for(int c=0;c<Columns;++c) {
        auto s=h_raw[size_t(r)*Columns+c].stat;
        fprintf(h_file.p,"%s,%d,%d,%d,%u,%u,%u,%u,%u,%u,%.17g,%.17g\n",
                name.c_str(),r/per,r%per,c,s.mid_attempt,s.left_attempt,s.right_attempt,
                s.vmf_max,s.ambiguous,s.failed,s.field_error,s.logz_width);
        if(s.failed||s.ambiguous)
            fprintf(stderr,"H failed root=%d col=%d middle=%u endpoint=%u ambiguous=%u field=%g logZ_width=%g\n",
                    r,c,s.mid_attempt,s.endpoint_attempt,s.ambiguous,s.field_error,s.logz_width);
    }
    h_file.flush();
    check_status(status,"H window redraw");
    fprintf(h_file.p,"# END,%d\n",nr*Columns);h_file.flush();
    std::vector<RootH> h_stats;for(int r=0;r<nr;++r)h_stats.push_back(accumulate_h(h_raw,r));
    fprintf(stderr,"H_seconds=%.9f\n",elapsed(start));
    start=Clock::now();
    setup_forks<<<blocks(size_t(Roles)*nr*Links),Threads>>>(roots.p,h.p,color.p,forks.p,nr);
    check_status(status,"fork setup");
    int max_sweep=haar?1:64,rows=0;
    for(int sweep=1;sweep<=max_sweep;++sweep){
        sweep_forks(forks.p,nr,s_mask,c_mask,beta,seed,sweep,status);
        check_pins<<<blocks(size_t(Roles)*nr*Links),Threads>>>(roots.p,h.p,color.p,forks.p,nr,status.p);
        check_status(status,"fork sweep and exact pin check");
        if(haar||sweep==16||sweep==64) {
            observe_forks<<<blocks(size_t(nr)*Roles),Threads>>>(forks.p,nr,fork_values.p,status.p);
            check_status(status,"fork observable");
            fork_values.pull(f.data(),f.size());
            write_rows(out,name,nr,sweep,u,plaq,f,h_stats);rows+=nr;
        }
    }
    fprintf(stderr,"inner_seconds=%.9f\n",elapsed(start));report_status(status);
    fprintf(out.p,"# END,%d\n",rows);out.flush();
}

// Deterministic arithmetic and synthetic calibration fixtures.
struct NormalRec { pf::B z,l; };
__global__ void normal_fixtures(NormalRec *out) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=5)return;
    double num[5]={0,1,142778601,142778601,1296};
    double den[5]={1,1e12,100000000,25000000,25};
    pf::B w=pf::rational(num[i],den[i]);
    out[i].z=pf::z_series(w);out[i].l=pf::log_bound(out[i].z);
}
struct FieldRec {
    Q represented;double error;pf::B lp;double width;
    uint32_t valid,bad,ambiguity;
};
__device__ pf::Data fixture(int f,Q &y) {
    Q I{1,0,0,0},i{0,1,0,0},j{0,0,1,0},k{0,0,0,1};
    pf::Data d{};d.beta=beta_exact(false);
    d.b3=pf::zero();d.b4=pf::zero();d.b5=pf::zero();
    d.L3=pf::iv(i);d.R3=pf::iv(j);d.L4=pf::iv(k);d.R4=pf::iv(i);
    y=Q{.5,.5,.5,.5};
    if(f==0){d.b4=pf::iv(Q{.5,-.25,.125,0});d.R4=pf::iv(I);y=I;}
    if(f==1){
        d.b3=pf::iv(Q{0x1p-40,0,0,0});d.b5=pf::iv(Q{0,0x1p-40,0,0});
        d.b4=pf::iv(Q{.5,.25,0,0});
    }
    if(f==2){
        d.b3=pf::scale(pf::iv(I),d.beta);d.b5=pf::scale(pf::iv(Q{0,-1,0,0}),d.beta);
        d.L3=d.R3=d.L4=d.R4=pf::iv(I);y=Q{-1,0,0,0};
    }
    if(f==3){
        d.b3=pf::scale(pf::iv(Q{5,0,0,0}),d.beta);
        d.b5=pf::scale(pf::iv(Q{0,-5,0,0}),d.beta);
        d.b4=pf::scale(pf::iv(Q{0,0,4,0}),d.beta);
    }
    return d;
}
__global__ void field_fixtures(FieldRec *out) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=4)return;
    Q y;auto d=fixture(i,y);double width=0;auto env=pf::prepare(d,width);
    auto lp=pf::middle_log(d,env,pf::unit(y),width);
    Q bad=env.represented;bad.a0+=.0001;
    out[i]={env.represented,env.error,lp,width,
            uint32_t(env.valid&&pf::ok(lp)&&lp.lo<=0),
            uint32_t(pf::error_bound(env.field,bad)>pf::Eps),
            uint32_t(pf::separated(pf::B{-1,-.9},pf::B{-.95,-.925})==0)};
}
void arithmetic(const char *norm_path,const char *field_path) {
    Device<NormalRec> norms(5);Device<FieldRec> fields(4);
    normal_fixtures<<<1,32>>>(norms.p);check(cudaGetLastError());
    field_fixtures<<<1,32>>>(fields.p);check(cudaGetLastError());
    NormalRec n[5];FieldRec f[4];norms.pull(n,5);fields.pull(f,4);
    File no(norm_path),fo(field_path);
    fprintf(no.p,"case,w_num,w_den,Z_lo,Z_hi,logZ_lo,logZ_hi\n");
    const char *name[]={"zero","small","beta2over4","beta2","maxw"};
    const char *num[]={"0","1","142778601","142778601","1296"};
    const char *den[]={"1","1000000000000","100000000","25000000","25"};
    for(int i=0;i<5;++i) {
        require(std::isfinite(n[i].z.lo)&&std::isfinite(n[i].z.hi)&&
                n[i].z.lo<=n[i].z.hi&&std::isfinite(n[i].l.lo)&&
                std::isfinite(n[i].l.hi)&&n[i].l.lo<=n[i].l.hi,"normalizer interval");
        fprintf(no.p,"%s,%s,%s,%.17g,%.17g,%.17g,%.17g\n",name[i],num[i],den[i],
                n[i].z.lo,n[i].z.hi,n[i].l.lo,n[i].l.hi);
    }
    no.flush();
    fprintf(fo.p,"fixture,B0,B1,B2,B3,field_error,logp_lo,logp_hi,logZ_width,valid,bad_field_rejected,ambiguity_rejected\n");
    const char *fn[]={"zero","small","cancel","max"};
    for(int i=0;i<4;++i){
        auto x=f[i];fprintf(fo.p,"%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%u,%u,%u\n",
             fn[i],x.represented.a0,x.represented.a1,x.represented.a2,x.represented.a3,
             x.error,x.lp.lo,x.lp.hi,x.width,x.valid,x.bad,x.ambiguity);
    }
    fo.flush();
    for(auto x:f)require(x.valid&&x.bad&&x.ambiguity,"field arithmetic control");
}
struct SyntheticRec { double value[5];pf::HStat stat; };
__global__ void synthetic_trials(int mode,uint32_t n,uint64_t seed,SyntheticRec *out) {
    uint32_t r=blockIdx.x*blockDim.x+threadIdx.x;if(r>=n)return;
    Q i{0,1,0,0},j{0,0,1,0},k{0,0,0,1};
    pf::Data d{};d.beta=beta_exact(false);d.L3=pf::iv(i);d.R3=pf::iv(j);
    d.L4=pf::iv(k);d.R4=pf::iv(i);d.b3=d.b4=d.b5=pf::zero();
    if(mode!=0){
        d.b3=pf::iv(Q{2,1,0,-.5});d.b4=pf::iv(Q{-.5,0,1,.25});
        d.b5=pf::iv(Q{.25,-1.5,.5,1});
    }
    pf::Triple t=mode==2?pf::direct(d,seed,r):pf::draw(d,seed,1,2,3,r,false);
    SyntheticRec result{};result.stat=t.stat;
    if(!t.stat.failed&&pf::finite_unit(t.x)&&pf::finite_unit(t.y)&&pf::finite_unit(t.z)){
        Q x=normal(t.x),y=normal(t.y),z=normal(t.z);
        Q xrot=qmul(qmul(qconj(i),x),j);
        Q zrot=qmul(qmul(k,z),qconj(i));
        result.value[0]=y.a0;result.value[1]=y.a0*y.a0;
        result.value[2]=dot4(xrot,y);result.value[3]=dot4(zrot,y);
        result.value[4]=dot4(xrot,zrot);
    }else result.stat.failed=1;
    out[r]=result;
}
void synthetic(const char *path) {
    constexpr int N=4096;
    Device<SyntheticRec> out(N);std::vector<SyntheticRec> h(N);
    File file(path);
    fprintf(file.p,"fixture,method,trial,y0,y0sq,dot3,dot5,enddot,mid_attempts,endpoint_attempts,vmf_max,field_error,logZ_width,ambiguous,cap_fail\n");
    for(int m=0;m<3;++m){
        synthetic_trials<<<blocks(N),Threads>>>(m,N,Seed+4000+100*(m+1),out.p);
        check(cudaGetLastError());out.pull(h.data(),N);
        for(int i=0;i<N;++i){
            auto x=h[i];
            fprintf(file.p,"%s,%s,%d",m?"tilted":"zero",m==2?"direct":"chord",i);
            for(double v:x.value)fprintf(file.p,",%.17g",v);
            auto s=x.stat;
            fprintf(file.p,",%u,%u,%u,%.17g,%.17g,%u,%u\n",s.mid_attempt,s.endpoint_attempt,
                    s.vmf_max,s.field_error,s.logz_width,s.ambiguous,s.failed);
        }
        file.flush();
        for(auto x:h)require(!x.stat.failed&&!x.stat.ambiguous,"synthetic rejection failed");
    }
    fprintf(file.p,"# END,%d\n",3*N);file.flush();
}
} // namespace pilot

int main(int argc,char **argv) try {
    require(argc>=2,"mode required");
    std::string mode=argv[1];
    if(mode=="geometry"){
        require(argc==4,"geometry output events and columns");
        pilot::write_geometry(pilot::geometry(),argv[2],argv[3]);
    } else if(mode=="arithmetic"){
        require(argc==4,"arithmetic normalizer and fields");
        pilot::arithmetic(argv[2],argv[3]);
    } else if(mode=="synthetic"){
        require(argc==3,"synthetic output");pilot::synthetic(argv[2]);
    } else {
        require(argc==3&&(mode=="haar"||mode=="timing"||mode=="benchmark"),"cell arguments");
        pilot::cell(mode,argv[2],pilot::geometry());
    }
    return 0;
} catch(const std::exception &error) {
    fprintf(stderr,"PAIR1fp failure: %s\n",error.what());return 1;
}
