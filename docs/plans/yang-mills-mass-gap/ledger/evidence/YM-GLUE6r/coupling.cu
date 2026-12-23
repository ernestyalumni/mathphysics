// Research-only GLUE6r: SU(2) Wilson paired heat-bath on an exact event DAG.
// Include the pinned GLUE3 su2_device.cuh (quaternion and Philox primitives).
#include "su2_device.cuh"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

constexpr unsigned RejectionCap = 4096;
constexpr unsigned Threads = 128;
constexpr size_t DeviceCap = 512ull * 1024 * 1024;

void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}
void require(bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
}
template<class T> struct Device {
    T *p = nullptr;
    size_t n;
    explicit Device(size_t count) : n(count) {
        if (count) check(cudaMalloc(reinterpret_cast<void **>(&p), count*sizeof(T)));
    }
    ~Device() { if (p) cudaFree(p); }
    Device(const Device &) = delete;
    Device &operator=(const Device &) = delete;
    void push(const T *x, size_t count) {
        require(count <= n, "device push size");
        if (count) check(cudaMemcpy(p, x, count*sizeof(T), cudaMemcpyHostToDevice));
    }
    void pull(T *x, size_t count) {
        require(count <= n, "device pull size");
        if (count) check(cudaMemcpy(x, p, count*sizeof(T), cudaMemcpyDeviceToHost));
    }
};

struct Event { uint32_t target, staple[18]; };
struct Counters {
    uint32_t updates, equal_fields, common, residual_draws, max_attempts, failed;
    double norm_error;
};
struct Result { Q x, y; Counters stats; };
struct Summary { Counters stats; uint32_t hamming; };
enum Mode { Maximal, Mixture };
enum Start { Cold, Haar };

__device__ inline double dot4(Q a, Q b) {
    return a.a0*b.a0 + a.a1*b.a1 + a.a2*b.a2 + a.a3*b.a3;
}
__device__ inline bool equal(Q a, Q b) {
    return a.a0 == b.a0 && a.a1 == b.a1 && a.a2 == b.a2 && a.a3 == b.a3;
}
__device__ inline Q normal(Q q) { return qscale(q, 1.0/sqrt(qnorm_sq(q))); }
__device__ inline double log_z(double a) {
    // E_Haar exp(a U0) = 2 I_1(a)/a, entire at zero.
    // For registered a <= 6*2.5115 (rounding allowance), 64 terms
    // make the positive omitted tail negligible compared to double rounding.
    double term = 1.0, sum = 1.0, u = a*a*0.25;
    for (unsigned k = 1; k <= 64; ++k) {
        term *= u / (double(k)*(k+1));
        sum += term;
    }
    return log(sum);
}

__device__ Q bounded_haar(Stream &rng, Counters &stats) {
    for (unsigned i = 1; i <= RejectionCap; ++i) {
        Q q{next_gaussian(rng), next_gaussian(rng), next_gaussian(rng), next_gaussian(rng)};
        double n = qnorm_sq(q);
        stats.max_attempts = max(stats.max_attempts, i);
        if (n > 1e-300) return qscale(q, 1.0/sqrt(n));
    }
    stats.failed = 1;
    return Q{1,0,0,0};
}

__device__ Q vmf(Q field, Stream &rng, Counters &stats) {
    double a = sqrt(qnorm_sq(field));
    if (!isfinite(a) || a > 15.07000001) {
        stats.failed = 1;
        return Q{1,0,0,0};
    }
    if (a == 0.0) return bounded_haar(rng, stats);
    // Exact Haar-envelope rejection for small concentration. No
    // small-but-nonzero approximation by a Haar marginal.
    if (a < 1.0) {
        for (unsigned i = 1; i <= RejectionCap; ++i) {
            stats.max_attempts = max(stats.max_attempts, i);
            Q q = bounded_haar(rng, stats);
            if (stats.failed) break;
            if (log(next_open01(rng)) <= dot4(field, q)-a) return q;
        }
    } else {
        // Kennedy–Pendleton construction, in the pinned quaternion
        // convention. The aligned spin is rotated to field/|field|.
        Q v = qscale(field, 1.0/a);
        for (unsigned i = 1; i <= RejectionCap; ++i) {
            stats.max_attempts = max(stats.max_attempts, i);
            double r1 = next_open01(rng), r2 = next_open01(rng), r3 = next_open01(rng);
            double c = cos(2.0*3.141592653589793*r2);
            double lambda2 = -(log(r1)+c*c*log(r3))/(2.0*a);
            double r4 = next_open01(rng);
            if (r4*r4 <= 1.0-lambda2) {
                double x0 = fmax(1.0-2.0*lambda2, -1.0);
                double r = sqrt(fmax(0.0,1.0-x0*x0));
                double ct = 2.0*next_open01(rng)-1.0;
                double st = sqrt(fmax(0.0,1.0-ct*ct));
                double phi = 2.0*3.141592653589793*next_open01(rng);
                return normal(qmul(Q{x0,r*st*cos(phi),r*st*sin(phi),r*ct}, v));
            }
        }
    }
    stats.failed = 1;
    return Q{1,0,0,0}; // sentinel; entire cell stops on failed flag
}

__device__ inline double log_ratio(Q delta_field, double delta_z, Q q) {
    return dot4(delta_field, q)-delta_z; // log density(Q)/density(P)
}

__device__ Result couple(Q p, Q q, Mode mode, Stream &rng) {
    Result result{};
    Counters &stats = result.stats;
    stats.updates = 1;
    stats.equal_fields = equal(p,q);
    if (stats.equal_fields) {
        result.x = vmf(p, rng, stats);
        result.y = result.x;
    } else {
        Q delta = qadd(q, qscale(p,-1.0));
        double dz = log_z(sqrt(qnorm_sq(q)))-log_z(sqrt(qnorm_sq(p)));
        if (mode == Maximal) {
            result.x = vmf(p, rng, stats);
            double lr = log_ratio(delta, dz, result.x);
            if (log(next_open01(rng)) <= fmin(0.0,lr)) {
                result.y = result.x;
            } else {
                bool accepted = false;
                // For d=|q_field-p_field|, the log-normalizer is
                // 1-Lipschitz, so log(q/p) <= 2d everywhere on S^3.
                // Divide residual acceptance by its valid envelope.
                double d = sqrt(qnorm_sq(delta));
                double envelope = -expm1(-2.0*d);
                if (!(envelope > 0.0) || !isfinite(envelope)) stats.failed = 1;
                for (unsigned i = 1; i <= RejectionCap && !stats.failed; ++i) {
                    stats.max_attempts = max(stats.max_attempts,i);
                    ++stats.residual_draws;
                    Q y = vmf(q,rng,stats);
                    double ratio = log_ratio(delta,dz,y);
                    // Scaling the residual acceptance by an envelope
                    // changes only efficiency, not the residual law.
                    if (ratio > 0.0) {
                        double numerator = -expm1(-ratio);
                        if (numerator > envelope || !isfinite(numerator)) {
                            stats.failed = 1;
                            break;
                        }
                        if (log(next_open01(rng)) < log(numerator)-log(envelope)) {
                            result.y = y;
                            accepted = true;
                            break;
                        }
                    }
                }
                if (!accepted) stats.failed = 1;
            }
        } else {
            bool accepted = false;
            for (unsigned i = 1; i <= RejectionCap && !stats.failed; ++i) {
                stats.max_attempts = max(stats.max_attempts,i);
                Q z = vmf(next_open01(rng)<0.5 ? p : q,rng,stats);
                double ratio = log_ratio(delta,dz,z);
                double threshold_p = 1.0/(1.0+exp(ratio));
                // Compute the complementary threshold independently to
                // avoid loss at the ends of the representable interval.
                double threshold_q = 1.0/(1.0+exp(-ratio));
                double u = next_open01(rng);
                bool ap = u < threshold_p, aq = u < threshold_q;
                if (!ap && !aq) continue;
                result.x = ap ? z : vmf(p,rng,stats);
                result.y = aq ? z : vmf(q,rng,stats);
                stats.residual_draws = !(ap && aq); // one lost marginal redraw
                accepted = true;
                break;
            }
            if (!accepted) stats.failed = 1;
        }
    }
    stats.common = equal(result.x,result.y);
    stats.norm_error = fmax(fabs(qnorm_sq(result.x)-1.0), fabs(qnorm_sq(result.y)-1.0));
    if (!isfinite(stats.norm_error) || stats.norm_error > 1e-12) stats.failed = 1;
    return result;
}

__device__ Q path_sum(const Q *links, const Event &event) {
    Q sum{0,0,0,0};
    for (int j=0; j<6; ++j) {
        const uint32_t *st = event.staple+3*j;
        Q a=links[st[0]], b=links[st[1]], c=links[st[2]];
        Q path = j%2==0 ? qmul(qmul(a,b),qconj(c)) : qmul(qmul(qconj(a),b),c);
        sum = qadd(sum,path);
    }
    return sum;
}
__global__ void initialize(Q *x,Q *y,size_t links,uint32_t root,uint32_t count,Start start,
                           uint64_t seed,uint32_t trial_base,uint32_t *failed) {
    size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i >= links*count) return;
    uint32_t trial=i/links, id=i%links;
    Q value{1,0,0,0};
    if (start==Haar) {
        Stream rng; stream_init(rng,seed,0,id,trial_base+trial);
        Counters stats{};
        value=bounded_haar(rng,stats);
        if (stats.failed) atomicOr(failed,1u);
    }
    x[i]=value;
    y[i]=id==root ? qscale(value,-1.0) : value;
}
__global__ void update(Q *x,Q *y,size_t links,const Event *events,uint32_t n_events,
                       uint32_t trials,Mode mode,double beta,uint64_t seed,
                       uint32_t stage,uint32_t trial_base,Counters *statistics) {
    size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i>=size_t(n_events)*trials) return;
    uint32_t trial=i/n_events;
    Event event=events[i%n_events];
    Q *a=x+size_t(trial)*links, *b=y+size_t(trial)*links;
    Q p=qscale(path_sum(a,event),beta), q=qscale(path_sum(b,event),beta);
    Stream rng; stream_init(rng,seed,stage,event.target,trial_base+trial);
    Result result=couple(p,q,mode,rng);
    a[event.target]=result.x; b[event.target]=result.y;
    statistics[i]=result.stats;
}
__global__ void summarize(const Q *x,const Q *y,size_t links,uint32_t trials,
                          const uint32_t *forward,uint32_t f_count,const Counters *statistics,
                          uint32_t n_events,Summary *output) {
    uint32_t trial=blockIdx.x*blockDim.x+threadIdx.x;
    if (trial>=trials) return;
    Summary result{};
    const Q *a=x+size_t(trial)*links,*b=y+size_t(trial)*links;
    for (uint32_t i=0;i<f_count;++i) result.hamming+=!equal(a[forward[i]],b[forward[i]]);
    for (uint32_t i=0;i<n_events;++i) {
        const Counters &s=statistics[size_t(trial)*n_events+i];
        result.stats.updates += s.updates;
        result.stats.equal_fields += s.equal_fields;
        result.stats.common += s.common;
        result.stats.residual_draws += s.residual_draws;
        result.stats.max_attempts=max(result.stats.max_attempts,s.max_attempts);
        result.stats.failed |= s.failed;
        result.stats.norm_error=fmax(result.stats.norm_error,s.norm_error);
    }
    output[trial]=result;
}

__global__ void local_trials(Q p,Q q,Mode mode,uint64_t seed,uint32_t base,uint32_t n,Result *out) {
    uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=n) return;
    Stream rng; stream_init(rng,seed,0,0,base+i);
    out[i]=couple(p,q,mode,rng);
}

using Link = std::array<int,5>;
struct Stage { std::vector<Event> events; std::vector<uint32_t> forward; };
struct Geometry {
    int rounds, mu, parity;
    uint32_t root;
    std::vector<Link> links;
    std::vector<Stage> stages;
};

int parity(Link a) { return ((a[0]+a[1]+a[2]+a[3])%2+2)%2; }
bool active(Link a,int stage) { return a[4]==(stage%8)/2 && parity(a)==stage%2; }
Link shifted(Link a,int dir,int step,int out_dir) { a[dir]+=step; a[4]=out_dir; return a; }
std::array<Link,18> expected_staples(Link a) {
    std::array<Link,18> out{};
    int mu=a[4], j=0;
    for (int nu=0;nu<4;++nu) if (nu!=mu) {
        Link x=a; x[4]=nu;
        Link z=shifted(a,nu,-1,nu);
        out[j++]=x; out[j++]=shifted(a,nu,1,mu); out[j++]=shifted(a,mu,1,nu);
        out[j++]=z; out[j++]=shifted(a,nu,-1,mu); out[j++]=shifted(z,mu,1,nu);
    }
    return out;
}

Geometry read_geometry(const std::string &path) {
    std::ifstream in(path);
    std::string tag;
    uint32_t n=0;
    Geometry g{};
    in >> tag >> g.rounds >> g.mu >> g.parity >> n >> g.root;
    require(in && tag=="GLUE6R1" && g.rounds>=1 && g.rounds<=2 && g.mu>=0 && g.mu<4 &&
            g.parity>=0 && g.parity<=1 && n>0 && n<=500000 && g.root<n,"geometry header");
    g.links.resize(n);
    for (uint32_t i=0;i<n;++i) {
        uint32_t id=0; auto &link=g.links[i];
        in>>id>>link[0]>>link[1]>>link[2]>>link[3]>>link[4];
        require(in && id==i && link[4]>=0 && link[4]<4 &&
                (i==0 || g.links[i-1]<link),"geometry link key/order");
    }
    require(g.links[g.root]==Link{g.parity,0,0,0,g.mu},"geometry root");
    for (int stage=0;stage<8*g.rounds;++stage) {
        int t,m,p; uint32_t ne=0,nf=0;
        in>>tag>>t>>m>>p>>ne>>nf;
        require(in && tag=="STAGE" && t==stage+1 && m==(stage%8)/2 && p==stage%2 &&
                ne<=n && nf<=n,"geometry stage header");
        Stage s; s.events.resize(ne); s.forward.resize(nf);
        for (uint32_t i=0;i<ne;++i) {
            Event &e=s.events[i]; in>>e.target;
            require(in && e.target<n && active(g.links[e.target],stage) &&
                    (i==0 || s.events[i-1].target<e.target),"geometry event order/class");
            auto expected=expected_staples(g.links[e.target]);
            for (int j=0;j<18;++j) {
                in>>e.staple[j];
                require(in && e.staple[j]<n && g.links[e.staple[j]]==expected[j] &&
                        !active(g.links[e.staple[j]],stage),"geometry staple path/class");
            }
        }
        in>>tag; require(in && tag=="FORWARD","geometry forward marker");
        for (uint32_t i=0;i<nf;++i) {
            in>>s.forward[i];
            require(in && s.forward[i]<n && (i==0 || s.forward[i-1]<s.forward[i]),"forward IDs");
        }
        g.stages.push_back(std::move(s));
    }
    in>>tag; require(in && tag=="END","geometry end marker");
    require(!(in>>tag),"trailing geometry data");
    return g;
}

unsigned blocks(size_t n) {
    require(n>0 && (n+Threads-1)/Threads<=2147483647u,"kernel grid");
    return unsigned((n+Threads-1)/Threads);
}
Mode read_mode(const std::string &s) {
    require(s=="maximal" || s=="mixture","mode"); return s=="maximal"?Maximal:Mixture;
}
Start read_start(const std::string &s) {
    require(s=="cold" || s=="haar","start"); return s=="cold"?Cold:Haar;
}
unsigned positive(const char *s,unsigned cap) {
    size_t used; unsigned long n=std::stoul(s,&used);
    require(used==std::string(s).size() && n>0 && n<=cap,"positive integer range"); return unsigned(n);
}
uint64_t seed_value(const char *s) {
    size_t used; unsigned long long n=std::stoull(s,&used);
    require(used==std::string(s).size() && s[0]!='-',"seed"); return n;
}
struct File {
    FILE *p;
    explicit File(const char *name) : p(fopen(name,"wx")) { require(p,"create-new output"); }
    ~File() { fclose(p); }
    void flush() { require(fflush(p)==0 && !ferror(p),"output write"); }
};

void lattice(const Geometry &g,const std::string &mode_name,const std::string &start_name,
             double beta,uint64_t seed,uint32_t trials,uint32_t batch,const char *out) {
    Mode mode=read_mode(mode_name); Start start=read_start(start_name);
    require(std::isfinite(beta) && beta>=0 && beta<=2.5115 && batch<=trials,"lattice arguments");
    size_t n=g.links.size(), max_events=0,max_forward=0;
    for (const Stage &s:g.stages) {
        max_events=std::max(max_events,s.events.size());
        max_forward=std::max(max_forward,s.forward.size());
    }
    size_t bytes=2*n*batch*sizeof(Q)+max_events*sizeof(Event)+max_forward*sizeof(uint32_t)
        +max_events*batch*sizeof(Counters)+batch*sizeof(Summary)+sizeof(uint32_t);
    require(bytes<=DeviceCap,"explicit device cap");
    std::cerr<<"links="<<n<<" batch="<<batch<<" explicit_bytes="<<bytes<<"\n";
    Device<Q> x(n*batch),y(n*batch);
    Device<Event> ev(max_events); Device<uint32_t> fw(max_forward),fail(1);
    Device<Counters> stat(max_events*batch); Device<Summary> summaries(batch);
    File file(out);
    fprintf(file.p,"beta,mode,start,T,mu,par,seed,trial,stage,hamming,possible,updates,equal_fields,common,residual_draws,max_attempts,norm_error\n");
    for (uint32_t base=0;base<trials;base+=batch) {
        uint32_t count=std::min(batch,trials-base),zero=0,error=0;
        fail.push(&zero,1);
        initialize<<<blocks(n*count),Threads>>>(x.p,y.p,n,g.root,count,start,seed,base,fail.p);
        check(cudaGetLastError()); fail.pull(&error,1); require(!error,"initial sampling failed");
        std::vector<std::vector<Summary>> all(g.stages.size()+1,std::vector<Summary>(count));
        for (Summary &s:all[0]) s.hamming=1;
        for (size_t t=0;t<g.stages.size();++t) {
            const Stage &s=g.stages[t];
            uint32_t ne=s.events.size(),nf=s.forward.size();
            ev.push(s.events.data(),ne); fw.push(s.forward.data(),nf);
            if (ne) {
                update<<<blocks(size_t(ne)*count),Threads>>>(x.p,y.p,n,ev.p,ne,count,mode,beta,seed,t+1,base,stat.p);
                check(cudaGetLastError());
            }
            summarize<<<blocks(count),Threads>>>(x.p,y.p,n,count,fw.p,nf,stat.p,ne,summaries.p);
            check(cudaGetLastError()); summaries.pull(all[t+1].data(),count);
            for (const Summary &z:all[t+1]) {
                require(!z.stats.failed && z.stats.updates==ne && z.stats.common>=z.stats.equal_fields &&
                        z.stats.common<=ne && z.hamming<=nf,"stage failure/counter invariant");
                if (beta==0.0) require(z.stats.common==ne && z.stats.equal_fields==ne,"beta zero common draws");
            }
        }
        for (uint32_t j=0;j<count;++j) for (size_t t=0;t<all.size();++t) {
            const Summary &z=all[t][j]; const Counters &s=z.stats;
            size_t possible=t?g.stages[t-1].forward.size():1;
            fprintf(file.p,"%.17g,%s,%s,%d,%d,%d,%llu,%u,%zu,%u,%zu,%u,%u,%u,%u,%u,%.17g\n",
                beta,mode_name.c_str(),start_name.c_str(),g.rounds,g.mu,g.parity,
                (unsigned long long)seed,base+j,t,z.hamming,possible,s.updates,s.equal_fields,
                s.common,s.residual_draws,s.max_attempts,s.norm_error);
        }
        file.flush();
        std::cerr<<"trials completed "<<base+count<<"/"<<trials<<"\n";
    }
}

void local(const std::string &mode_name,const std::string &name,uint64_t seed,uint32_t n,const char *out) {
    Mode mode=read_mode(mode_name);
    Q p{},q{};
    if (name=="zero") {}
    else if (name=="identical") { p=Q{1,0,0,0}; q=p; }
    else if (name=="opposite") { p=Q{1,0,0,0}; q=Q{-1,0,0,0}; }
    else if (name=="unequal") { p=Q{0.5,0,0,0}; q=Q{0,2,0,0}; }
    else throw std::runtime_error("local case");
    Device<Result> d(n); std::vector<Result> data(n);
    local_trials<<<blocks(n),Threads>>>(p,q,mode,seed,0,n,d.p);
    check(cudaGetLastError()); d.pull(data.data(),n);
    File file(out);
    fprintf(file.p,"mode,case,seed,trial,x0,x1,x2,x3,y0,y1,y2,y3,equal,equal_fields,residual_draws,max_attempts,norm_error\n");
    for (uint32_t i=0;i<n;++i) {
        const Result &r=data[i]; const Counters &s=r.stats;
        require(!s.failed && s.common>=s.equal_fields,"local control sampler failure");
        fprintf(file.p,"%s,%s,%llu,%u,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%u,%u,%u,%u,%.17g\n",
                mode_name.c_str(),name.c_str(),(unsigned long long)seed,i,
                r.x.a0,r.x.a1,r.x.a2,r.x.a3,r.y.a0,r.y.a1,r.y.a2,r.y.a3,
                s.common,s.equal_fields,s.residual_draws,s.max_attempts,s.norm_error);
    }
    file.flush();
}

int main(int argc,char **argv) try {
    require(argc>=2,"usage: glue6r lattice|local ...");
    std::string command=argv[1];
    if (command=="lattice") {
        require(argc==10,"lattice GEOMETRY MODE START BETA SEED TRIALS BATCH NEW_CSV");
        size_t consumed=0; double beta=std::stod(argv[5],&consumed);
        require(consumed==std::string(argv[5]).size(),"beta");
        lattice(read_geometry(argv[2]),argv[3],argv[4],beta,seed_value(argv[6]),
                positive(argv[7],65536),positive(argv[8],64),argv[9]);
    } else if (command=="local") {
        require(argc==7,"local MODE CASE SEED TRIALS NEW_CSV");
        local(argv[2],argv[3],seed_value(argv[4]),positive(argv[5],65536),argv[6]);
    } else throw std::runtime_error("unknown command");
    return 0;
} catch (const std::exception &error) {
    std::fprintf(stderr,"GLUE6r failure: %s\n",error.what());
    return 1;
}
