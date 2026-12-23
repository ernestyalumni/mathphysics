// Research-only GLUE6li bounded paired-shell diagnostic.
// Reuse the frozen GLUE6r native quaternion, Philox and scaled maximal
// coupling implementation. The primary GLUE6r executable is unchanged.
#define main glue6r_primary_cli_main
#include "coupling.cu"
#undef main

#include <map>
#include <memory>
#include <set>
#include <sstream>

using Anchor = std::array<int,4>;
constexpr double PhysicalBeta = 2.3898;
constexpr int LatticeSide = 16;
constexpr uint32_t Sites = LatticeSide*LatticeSide*LatticeSide*LatticeSide;
constexpr uint32_t OuterLinks = 4*Sites;
constexpr int GeometryFree = 80;
constexpr int GeometrySquares = 248;

enum LinkKind { FreeLink, CommonPin, ShellPin };

double host_norm_sq(Q q) {
    return q.a0*q.a0+q.a1*q.a1+q.a2*q.a2+q.a3*q.a3;
}
bool host_equal(Q a,Q b) {
    return a.a0==b.a0 && a.a1==b.a1 && a.a2==b.a2 && a.a3==b.a3;
}
Q host_negative(Q q) { return Q{-q.a0,-q.a1,-q.a2,-q.a3}; }

int cell_coordinate(int x) { return x>=0 ? x/2 : (x-1)/2; }
LinkKind link_kind(Link a) {
    Anchor cell{};
    for (int k=0;k<4;++k) {
        cell[k]=cell_coordinate(a[k]);
        require(cell[k]>=-1 && cell[k]<=1,"link outside buffer");
    }
    if (cell==Anchor{0,0,0,0}) return FreeLink;
    if (cell==Anchor{1,-1,0,0}) return (a[0]==3 || a[1]==-2) ? ShellPin : FreeLink;
    return CommonPin;
}
std::vector<Link> pin_keys(LinkKind kind) {
    std::vector<Link> keys;
    for (int t=-2;t<=3;++t) for (int x=-2;x<=3;++x)
        for (int u=-2;u<=3;++u) for (int v=-2;v<=3;++v)
            for (int dir=0;dir<4;++dir) {
                Link a{t,x,u,v,dir};
                if (link_kind(a)==kind) keys.push_back(a);
            }
    return keys;
}

struct PilotGeometry {
    std::vector<Link> links;
    std::vector<LinkKind> kinds;
    std::map<Link,uint32_t> index;
    std::array<std::vector<Event>,8> stages;
    uint32_t D_id=0,V_id=0;
};

std::array<Link,4> square_links(Anchor a,int i,int j) {
    Link base{a[0],a[1],a[2],a[3],i}, other{a[0],a[1],a[2],a[3],j};
    return {base,shifted(base,i,1,j),shifted(base,j,1,i),other};
}
Anchor anchor_shift(Anchor a,int k,int step) { a[k]+=step; return a; }

PilotGeometry read_pilot_geometry(const char *path) {
    std::ifstream in(path);
    PilotGeometry g;
    std::string tag;
    uint32_t n=0,nfree=0,nsquares=0;
    in>>tag>>n>>nfree>>nsquares>>g.D_id>>g.V_id;
    require(in && tag=="GLUE6LI1" && n>0 && n<=1520 && nfree==GeometryFree &&
            nsquares==GeometrySquares && g.D_id<n && g.V_id<n,"geometry header");
    g.links.resize(n); g.kinds.resize(n);
    for (uint32_t i=0;i<n;++i) {
        uint32_t id=0; int code=-1; Link &a=g.links[i];
        in>>id>>a[0]>>a[1]>>a[2]>>a[3]>>a[4]>>code;
        require(in && id==i && a[4]>=0 && a[4]<4 && code==link_kind(a) &&
                (i==0 || g.links[i-1]<a),"geometry ordered link/kind");
        g.kinds[i]=LinkKind(code); g.index[a]=i;
    }
    require(g.links[g.D_id]==Link{1,0,0,0,0} && g.kinds[g.D_id]==FreeLink &&
            g.links[g.V_id]==Link{3,-1,0,0,1} && g.kinds[g.V_id]==ShellPin,"D or V key");
    std::set<Link> expected_free;
    for (Link a:pin_keys(FreeLink)) expected_free.insert(a);
    require(expected_free.size()==GeometryFree,"free geometry");
    std::set<Link> found_free,found_state;
    for (int stage=0;stage<8;++stage) {
        int st=-1,mu=-1,par=-1; uint32_t count=0;
        in>>tag>>st>>mu>>par>>count;
        require(in && tag=="STAGE" && st==stage && mu==stage/2 && par==stage%2 &&
                count<=GeometryFree,"stage header");
        auto &events=g.stages[stage]; events.resize(count);
        for (uint32_t k=0;k<count;++k) {
            Event &e=events[k]; in>>e.target;
            require(in && e.target<n && g.kinds[e.target]==FreeLink &&
                    active(g.links[e.target],stage) && (k==0 || events[k-1].target<e.target),
                    "stage target");
            Link a=g.links[e.target];
            require(found_free.insert(a).second,"duplicate free target");
            found_state.insert(a);
            auto dependencies=expected_staples(a);
            for (int j=0;j<18;++j) {
                in>>e.staple[j];
                require(in && e.staple[j]<n && g.links[e.staple[j]]==dependencies[j] &&
                        !active(g.links[e.staple[j]],stage),"staple path/class");
                found_state.insert(dependencies[j]);
            }
        }
    }
    require(found_free==expected_free && found_state==std::set<Link>(g.links.begin(),g.links.end()),
            "compact free/state coverage");
    // Independently re-enumerate every active plaquette from free anchors.
    using SquareKey=std::array<int,6>;
    std::map<SquareKey,std::array<Link,4>> expected;
    std::set<Anchor> anchors;
    for (Link a:expected_free) anchors.insert(Anchor{a[0],a[1],a[2],a[3]});
    for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) for (Anchor a:anchors)
        for (Anchor base:{a,anchor_shift(a,i,-1),anchor_shift(a,j,-1)}) {
            SquareKey key{base[0],base[1],base[2],base[3],i,j};
            expected[key]=square_links(base,i,j);
        }
    require(expected.size()==GeometrySquares,"active plaquette count");
    uint32_t count=0; in>>tag>>count;
    require(in && tag=="PLAQUETTES" && count==GeometrySquares,"plaquette header");
    for (auto const &item:expected) {
        SquareKey key{};
        for (int &v:key) in>>v;
        require(in && key==item.first,"plaquette key/order");
        for (int k=0;k<4;++k) {
            uint32_t id=0; in>>id;
            require(in && id<n && g.links[id]==item.second[k],"plaquette edge");
        }
    }
    in>>tag; require(in && tag=="END" && !(in>>tag),"geometry end");
    return g;
}

struct RunCounts {
    uint32_t failed, max_attempts, norm_failures, noncommon_beta0;
};
__device__ void record(Counters s,RunCounts *out,double beta) {
    if (s.failed) atomicOr(&out->failed,1u);
    atomicMax(&out->max_attempts,s.max_attempts);
    if (s.norm_error>1e-12 || !isfinite(s.norm_error)) atomicOr(&out->norm_failures,1u);
    if (beta==0.0 && (!s.common || !s.equal_fields)) atomicOr(&out->noncommon_beta0,1u);
}

__global__ void paired_init(Q *x,Q *y,const Q *pins,const uint32_t *kinds,
                            size_t n,uint32_t pairs,uint32_t V_id,uint64_t seed,RunCounts *out) {
    size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i>=n*pairs) return;
    uint32_t pair=i/n, id=i%n;
    Q q=pins[id];
    if (kinds[id]==FreeLink) {
        q=Q{1,0,0,0};
        if (pair>=pairs/2) {
            Stream rng; stream_init(rng,seed,0,id,pair);
            Counters stats{}; q=bounded_haar(rng,stats);
            if (stats.failed) atomicOr(&out->failed,1u);
        }
    }
    x[i]=q; y[i]=(id==V_id) ? qscale(q,-1.0) : q;
}

__global__ void paired_step(Q *x,Q *y,size_t n,uint32_t pairs,const Event *events,uint32_t ne,
                            double beta,uint64_t seed,uint32_t sweep,RunCounts *out) {
    size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i>=size_t(ne)*pairs) return;
    uint32_t pair=i/ne; Event event=events[i%ne];
    Q *a=x+size_t(pair)*n, *b=y+size_t(pair)*n;
    Q p=qscale(path_sum(a,event),beta), q=qscale(path_sum(b,event),beta);
    Stream rng; stream_init(rng,seed,sweep,event.target,pair);
    Result z=couple(p,q,Maximal,rng);
    record(z.stats,out,beta);
    a[event.target]=z.x; b[event.target]=z.y;
}

void check_run(Device<RunCounts> &counts) {
    RunCounts out{}; counts.pull(&out,1);
    require(!out.failed && !out.norm_failures && !out.noncommon_beta0 &&
            out.max_attempts<=RejectionCap,"bounded coupling/norm/beta0 failure");
}

void write_q(FILE *out,Q q) {
    fprintf(out,",%.17g,%.17g,%.17g,%.17g",q.a0,q.a1,q.a2,q.a3);
}

using PinMap = std::map<Link,Q>;

std::vector<std::string> csv_fields(const std::string &line) {
    std::vector<std::string> out; std::stringstream stream(line); std::string token;
    while (std::getline(stream,token,',')) out.push_back(token);
    return out;
}
int int_token(const std::string &token) {
    size_t n=0; int value=std::stoi(token,&n);
    require(n==token.size() && std::to_string(value)==token,"integer token");
    return value;
}
double real_token(const std::string &token) {
    size_t n=0; double value=std::stod(token,&n);
    require(n==token.size() && std::isfinite(value),"real token");
    return value;
}

std::vector<PinMap> read_pins(const char *path,int cases) {
    std::ifstream in(path);
    std::string line;
    std::getline(in,line);
    require(in && line=="case,kind,t,x,u,v,dir,q0,q1,q2,q3","pins header");
    std::vector<PinMap> result(cases);
    for (int c=0;c<cases;++c) for (LinkKind k:{CommonPin,ShellPin}) {
        std::string kind=k==CommonPin?"z":"shell0";
        for (Link a:pin_keys(k)) {
            require(bool(std::getline(in,line)),"short pins CSV");
            auto fields=csv_fields(line);
            require(fields.size()==11 && int_token(fields[0])==c && fields[1]==kind,"pin case/kind");
            for (int i=0;i<5;++i) require(int_token(fields[i+2])==a[i],"pin key/order");
            Q q{real_token(fields[7]),real_token(fields[8]),real_token(fields[9]),real_token(fields[10])};
            require(std::abs(host_norm_sq(q)-1.0)<=1e-12,"pin norm");
            result[c].emplace(a,q);
        }
    }
    require(!std::getline(in,line),"trailing pins rows");
    return result;
}

void write_pin_rows(FILE *file,int c,const PinMap &pins) {
    for (LinkKind k:{CommonPin,ShellPin}) {
        const char *kind=k==CommonPin?"z":"shell0";
        for (Link a:pin_keys(k)) {
            auto entry=pins.find(a); require(entry!=pins.end(),"missing pin");
            fprintf(file,"%d,%s,%d,%d,%d,%d,%d",c,kind,a[0],a[1],a[2],a[3],a[4]);
            write_q(file,entry->second); fputc('\n',file);
        }
    }
}

PinMap synthetic_pins(bool benchmark) {
    PinMap result;
    for (LinkKind k:{CommonPin,ShellPin}) for (Link a:pin_keys(k)) result[a]=Q{1,0,0,0};
    // GLUE6l common signs at h=(2,-1,0,0), b=(1,0,0,0).
    if (benchmark) for (Link a:{Link{2,-1,0,-1,1},Link{1,0,0,-1,0},
                                Link{2,-1,0,-1,2},Link{2,-1,-1,0,3}}) {
        require(link_kind(a)==CommonPin && result.count(a),"synthetic pin assignment");
        result[a]=Q{-1,0,0,0};
    }
    return result;
}

struct Endpoint { Q d0,d1; };

void sample_case(const PilotGeometry &g,const PinMap &pinned,int case_id,double beta,uint64_t seed,
                 uint32_t pairs,FILE *out) {
    require(pairs==64 || pairs==128,"fixed pair count");
    size_t n=g.links.size();
    size_t max_events=0;
    for (auto const &events:g.stages) max_events=std::max(max_events,events.size());
    size_t bytes=2*n*pairs*sizeof(Q)+n*(sizeof(Q)+sizeof(uint32_t))
                 +GeometryFree*sizeof(Event)+sizeof(RunCounts);
    require(bytes<=DeviceCap,"masked explicit device cap");
    std::cerr<<"paired case "<<case_id<<" n="<<n<<" pairs="<<pairs
             <<" explicit_bytes="<<bytes<<"\n";
    std::vector<Q> pins(n,Q{1,0,0,0});
    std::vector<uint32_t> kinds(n);
    for (size_t i=0;i<n;++i) {
        kinds[i]=g.kinds[i];
        if (g.kinds[i]!=FreeLink) {
            auto entry=pinned.find(g.links[i]); require(entry!=pinned.end(),"compact pin missing");
            pins[i]=entry->second;
        }
    }
    Device<Q> d_pins(n),x(n*pairs),y(n*pairs);
    Device<uint32_t> d_kinds(n);
    Device<Event> events(GeometryFree);
    std::array<uint32_t,9> offsets{};
    std::vector<Event> flattened;
    for (int stage=0;stage<8;++stage) {
        offsets[stage]=flattened.size();
        flattened.insert(flattened.end(),g.stages[stage].begin(),g.stages[stage].end());
    }
    offsets[8]=flattened.size(); require(flattened.size()==GeometryFree,"event coverage");
    d_pins.push(pins.data(),n); d_kinds.push(kinds.data(),n);
    events.push(flattened.data(),flattened.size());
    Device<RunCounts> counts(1); RunCounts empty{}; counts.push(&empty,1);
    paired_init<<<blocks(n*pairs),Threads>>>(x.p,y.p,d_pins.p,d_kinds.p,n,pairs,g.V_id,seed,counts.p);
    check(cudaGetLastError()); check_run(counts);
    std::vector<Q> a(n*pairs),b(n*pairs);
    std::array<std::vector<Endpoint>,2> snapshots{std::vector<Endpoint>(pairs),std::vector<Endpoint>(pairs)};
    for (uint32_t sweep=1;sweep<=200;++sweep) {
        for (int stage=0;stage<8;++stage) {
            uint32_t ne=offsets[stage+1]-offsets[stage];
            if (!ne) continue;
            paired_step<<<blocks(size_t(ne)*pairs),Threads>>>(x.p,y.p,n,pairs,
                events.p+offsets[stage],ne,beta,seed,sweep,counts.p);
            check(cudaGetLastError());
        }
        if (sweep==100 || sweep==200) {
            check_run(counts);
            x.pull(a.data(),a.size()); y.pull(b.data(),b.size());
            auto &snap=snapshots[sweep/100-1];
            for (uint32_t pair=0;pair<pairs;++pair) {
                size_t off=size_t(pair)*n;
                for (size_t id=0;id<n;++id) {
                    Q p=a[off+id],q=b[off+id];
                    require(std::abs(host_norm_sq(p)-1.0)<=1e-12 &&
                            std::abs(host_norm_sq(q)-1.0)<=1e-12,"endpoint norm");
                    if (g.kinds[id]!=FreeLink) {
                        Q expected=id==g.V_id?host_negative(pins[id]):pins[id];
                        require(host_equal(p,pins[id]) && host_equal(q,expected),"pinned link changed");
                    } else if (beta==0.0) require(host_equal(p,q),"beta0 free endpoint mismatch");
                }
                snap[pair]=Endpoint{a[off+g.D_id],b[off+g.D_id]};
            }
        }
    }
    for (uint32_t pair=0;pair<pairs;++pair) for (int checkpoint=0;checkpoint<2;++checkpoint) {
        const Endpoint &e=snapshots[checkpoint][pair];
        fprintf(out,"%d,%s,%u,%d",case_id,pair<pairs/2?"cold":"haar",pair,100*(checkpoint+1));
        write_q(out,e.d0); write_q(out,e.d1); fputc('\n',out);
    }
    require(fflush(out)==0 && !ferror(out),"endpoint output");
    RunCounts final{}; counts.pull(&final,1);
    std::cerr<<"paired case "<<case_id<<" completed max_attempts="<<final.max_attempts<<"\n";
}

int wrap(int x) { return (x%LatticeSide+LatticeSide)%LatticeSide; }
uint32_t site_id(Anchor a) {
    uint32_t id=0;
    for (int k=0;k<4;++k) id=id*LatticeSide+wrap(a[k]);
    return id;
}
uint32_t link_id(Link a) { return 4*site_id({a[0],a[1],a[2],a[3]})+a[4]; }
Anchor site_anchor(uint32_t site) {
    Anchor a{};
    for (int k=3;k>=0;--k) { a[k]=site%LatticeSide; site/=LatticeSide; }
    return a;
}
struct OuterGeometry {
    std::array<std::vector<Event>,8> stages;
    OuterGeometry() {
        for (uint32_t site=0;site<Sites;++site) {
            Anchor a=site_anchor(site);
            for (int mu=0;mu<4;++mu) {
                Link link{a[0],a[1],a[2],a[3],mu};
                Event event{}; event.target=4*site+mu;
                auto dependencies=expected_staples(link);
                for (int j=0;j<18;++j) event.staple[j]=link_id(dependencies[j]);
                stages[2*mu+parity(link)].push_back(event);
            }
        }
        for (auto const &stage:stages) require(stage.size()==OuterLinks/8,"outer stage size");
    }
};

__global__ void outer_init(Q *out,Start start,uint64_t seed,RunCounts *counts) {
    uint32_t id=blockIdx.x*blockDim.x+threadIdx.x;
    if (id>=OuterLinks) return;
    Q q{1,0,0,0};
    if (start==Haar) {
        Stream rng; stream_init(rng,seed,0,id,0);
        Counters stats{}; q=bounded_haar(rng,stats);
        if (stats.failed) atomicOr(&counts->failed,1u);
    }
    out[id]=q;
}
__global__ void outer_step(Q *field,const Event *events,uint32_t n,bool hb,double beta,
                           uint64_t seed,uint32_t sweep,RunCounts *counts) {
    uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=n) return;
    Event event=events[i]; Q staple=path_sum(field,event);
    Q q{}; Counters stats{};
    if (hb) {
        Stream rng; stream_init(rng,seed,sweep,event.target,0);
        q=vmf(qscale(staple,beta),rng,stats);
    } else {
        q=normal(overrelax(field[event.target],qconj(staple)));
    }
    stats.norm_error=fabs(qnorm_sq(q)-1.0);
    if (!isfinite(stats.norm_error) || stats.norm_error>1e-12) stats.failed=1;
    if (stats.failed) atomicOr(&counts->failed,1u);
    atomicMax(&counts->max_attempts,stats.max_attempts);
    field[event.target]=q;
}

Q host_conjugate(Q q) { return Q{q.a0,-q.a1,-q.a2,-q.a3}; }
Q host_multiply(Q x,Q y) {
    return Q{x.a0*y.a0-x.a1*y.a1-x.a2*y.a2-x.a3*y.a3,
        x.a0*y.a1+y.a0*x.a1-(x.a2*y.a3-x.a3*y.a2),
        x.a0*y.a2+y.a0*x.a2-(x.a3*y.a1-x.a1*y.a3),
        x.a0*y.a3+y.a0*x.a3-(x.a1*y.a2-x.a2*y.a1)};
}
double plaquette_mean(const std::vector<Q> &field) {
    double sum=0;
    for (uint32_t site=0;site<Sites;++site) {
        Anchor a=site_anchor(site);
        for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
            auto keys=square_links(a,i,j);
            Q value=host_multiply(host_multiply(host_multiply(field[link_id(keys[0])],
                field[link_id(keys[1])]),host_conjugate(field[link_id(keys[2])])),
                host_conjugate(field[link_id(keys[3])]));
            sum+=value.a0;
        }
    }
    return sum/(6.0*Sites);
}
PinMap extract_pins(const std::vector<Q> &field) {
    PinMap result;
    for (LinkKind k:{CommonPin,ShellPin})
        for (Link a:pin_keys(k)) {
            Q q=field[link_id(a)];
            require(std::abs(host_norm_sq(q)-1.0)<=1e-12,"outer pin norm");
            result.emplace(a,q);
        }
    return result;
}
void outer_run(bool probe,const char *pin_file,const char *trajectory_file) {
    const uint32_t cases=probe?1:2, rounds=probe?10:540;
    OuterGeometry geometry;
    Device<Event> events(OuterLinks);
    std::vector<Event> flat;
    for (auto const &stage:geometry.stages) flat.insert(flat.end(),stage.begin(),stage.end());
    events.push(flat.data(),flat.size());
    Device<Q> field(OuterLinks); Device<RunCounts> counts(1);
    std::vector<Q> host(OuterLinks);
    std::unique_ptr<File> pins;
    if (!probe) {
        pins.reset(new File(pin_file));
        fprintf(pins->p,"case,kind,t,x,u,v,dir,q0,q1,q2,q3\n");
    }
    File trajectory(trajectory_file);
    fprintf(trajectory.p,"chain,round,seed,plaquette,save_case\n");
    for (uint32_t chain=0;chain<cases;++chain) {
        uint64_t seed=probe?7326061002ull:7326061100ull+chain;
        RunCounts empty{}; counts.push(&empty,1);
        outer_init<<<blocks(OuterLinks),Threads>>>(field.p,chain?Haar:Cold,seed,counts.p);
        check(cudaGetLastError()); check_run(counts);
        for (uint32_t round=1;round<=rounds;++round) {
            for (uint32_t k=0;k<4;++k) for (int stage=0;stage<8;++stage) {
                uint32_t sweep=4*(round-1)+k+1, n=OuterLinks/8;
                outer_step<<<blocks(n),Threads>>>(field.p,events.p+size_t(stage)*n,n,k==0,
                                                 PhysicalBeta,seed,sweep,counts.p);
                check(cudaGetLastError());
            }
            if (round%100==0 || round==rounds) {
                check_run(counts); field.pull(host.data(),host.size());
                int save_case=-1;
                if (!probe && (round==500 || round==540)) {
                    save_case=2*chain+(round==540);
                    write_pin_rows(pins->p,save_case,extract_pins(host));
                    pins->flush();
                }
                fprintf(trajectory.p,"%u,%u,%llu,%.17g,%d\n",chain,round,
                        (unsigned long long)seed,plaquette_mean(host),save_case);
                trajectory.flush();
                std::cerr<<"outer chain "<<chain<<" round "<<round<<"/"<<rounds<<"\n";
            }
        }
    }
}

int main(int argc,char **argv) try {
    require(argc>=2,"paired pilot usage");
    std::string mode=argv[1];
    if (mode=="synthetic") {
        require(argc==6,"synthetic GEOMETRY zero|benchmark NEW_PINS NEW_ENDPOINTS");
        PilotGeometry g=read_pilot_geometry(argv[2]);
        std::string target=argv[3];
        require(target=="zero" || target=="benchmark","synthetic target");
        bool benchmark=target=="benchmark";
        PinMap p=synthetic_pins(benchmark);
        File pin_file(argv[4]);
        fprintf(pin_file.p,"case,kind,t,x,u,v,dir,q0,q1,q2,q3\n");
        write_pin_rows(pin_file.p,0,p); pin_file.flush();
        File endpoints(argv[5]);
        fprintf(endpoints.p,"case,start,pair,sweep,d000,d001,d002,d003,d100,d101,d102,d103\n");
        sample_case(g,p,0,benchmark?PhysicalBeta:0.0,benchmark?7326061001ull:7326061000ull,
                    64,endpoints.p);
        endpoints.flush();
    } else if (mode=="outer-probe") {
        require(argc==3,"outer-probe NEW_TRAJECTORY");
        outer_run(true,nullptr,argv[2]);
    } else if (mode=="outer-pins") {
        require(argc==4,"outer-pins NEW_PINS NEW_TRAJECTORY");
        outer_run(false,argv[2],argv[3]);
    } else if (mode=="paired") {
        require(argc==5,"paired GEOMETRY PINS NEW_ENDPOINTS");
        PilotGeometry g=read_pilot_geometry(argv[2]);
        auto pins=read_pins(argv[3],4);
        File endpoints(argv[4]);
        fprintf(endpoints.p,"case,start,pair,sweep,d000,d001,d002,d003,d100,d101,d102,d103\n");
        for (int c=0;c<4;++c)
            sample_case(g,pins[c],c,PhysicalBeta,7326061200ull+c,128,endpoints.p);
        endpoints.flush();
    } else throw std::runtime_error("unknown paired pilot mode");
    return 0;
} catch (const std::exception &error) {
    std::fprintf(stderr,"GLUE6li failure: %s\n",error.what());
    return 1;
}
