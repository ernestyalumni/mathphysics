// Held-out gauge collar snapshot; the primary executable and kernels
// remain unchanged. Reuse the exact pinned production coupling.
#define main glue6r_primary_cli_main
#include "coupling.cu"
#undef main

#include <set>

struct Edge { uint32_t link, tail, head; };

std::vector<Edge> read_collar(const char *path,const Geometry &g) {
    std::ifstream in(path);
    std::string tag;
    uint32_t n=0,vertices=0;
    in>>tag>>n>>vertices;
    require(in && tag=="GLUE6R_COLLAR1" && n>0 && n<=g.links.size() && vertices>0,"collar header");
    std::vector<Edge> edges(n);
    std::set<uint32_t> ids;
    for (uint32_t i=0;i<n;++i) {
        Edge &e=edges[i];
        in>>e.link>>e.tail>>e.head;
        require(in && e.link<g.links.size() && e.tail<vertices && e.head<vertices && e.head!=e.tail
                && (i==0 || edges[i-1].link<e.link),"collar IDs");
        ids.insert(e.link);
    }
    in>>tag; require(in && tag=="END" && !(in>>tag),"collar end");
    for (uint32_t e:g.stages.back().forward) require(ids.count(e)==1,"missing F_T link");
    return edges;
}

double norm_sq_host(Q q) {
    return q.a0*q.a0 + q.a1*q.a1 + q.a2*q.a2 + q.a3*q.a3;
}

void quaternion(FILE *file,Q q) {
    fprintf(file,",%.17g,%.17g,%.17g,%.17g",q.a0,q.a1,q.a2,q.a3);
}

void snapshot(const Geometry &g,const std::vector<Edge> &collar,const char *raw,const char *start_file) {
    constexpr uint64_t seed=7326060600ull;
    constexpr double beta=2.3898;
    require(g.rounds==1 && g.mu==3 && g.parity==1,"fixed snapshot geometry");
    size_t n=g.links.size(),max_events=0,max_forward=0;
    for (const Stage &s:g.stages) {
        max_events=std::max(max_events,s.events.size());
        max_forward=std::max(max_forward,s.forward.size());
    }
    size_t bytes=2*n*sizeof(Q)+max_events*(sizeof(Event)+sizeof(Counters))
               +max_forward*sizeof(uint32_t)+sizeof(Summary)+sizeof(uint32_t);
    require(bytes<=DeviceCap,"snapshot device cap");
    std::cerr<<"snapshot links="<<n<<" explicit_bytes="<<bytes<<"\n";
    Device<Q> x(n),y(n);
    Device<Event> ev(max_events);
    Device<uint32_t> fw(max_forward),fail(1);
    Device<Counters> stats(max_events);
    Device<Summary> summary(1);
    uint32_t zero=0,error=0;
    fail.push(&zero,1);
    initialize<<<blocks(n),Threads>>>(x.p,y.p,n,g.root,1,Haar,seed,0,fail.p);
    check(cudaGetLastError()); fail.pull(&error,1); require(!error,"snapshot initialization");
    Q initial_x{},initial_y{};
    check(cudaMemcpy(&initial_x,x.p+g.root,sizeof(Q),cudaMemcpyDeviceToHost));
    check(cudaMemcpy(&initial_y,y.p+g.root,sizeof(Q),cudaMemcpyDeviceToHost));
    Summary result{};
    for (size_t t=0;t<g.stages.size();++t) {
        const Stage &s=g.stages[t];
        uint32_t ne=s.events.size(),nf=s.forward.size();
        ev.push(s.events.data(),ne); fw.push(s.forward.data(),nf);
        if (ne) {
            update<<<blocks(ne),Threads>>>(x.p,y.p,n,ev.p,ne,1,Mixture,beta,seed,t+1,0,stats.p);
            check(cudaGetLastError());
        }
        summarize<<<1,Threads>>>(x.p,y.p,n,1,fw.p,nf,stats.p,ne,summary.p);
        check(cudaGetLastError()); summary.pull(&result,1);
        require(!result.stats.failed && result.stats.updates==ne && result.hamming<=nf
                && result.stats.common>=result.stats.equal_fields,"snapshot stage failure");
    }
    std::vector<Q> a(n),b(n);
    x.pull(a.data(),n); y.pull(b.data(),n);
    uint32_t mismatch=0;
    double raw_chord=0.0;
    for (Edge edge:collar) {
        Q p=a[edge.link],q=b[edge.link];
        require(std::abs(norm_sq_host(p)-1)<1e-12 && std::abs(norm_sq_host(q)-1)<1e-12,"snapshot norm");
        mismatch += !(p.a0==q.a0 && p.a1==q.a1 && p.a2==q.a2 && p.a3==q.a3);
        Q d{p.a0-q.a0,p.a1-q.a1,p.a2-q.a2,p.a3-q.a3};
        raw_chord+=std::sqrt(norm_sq_host(d));
    }
    require(mismatch==result.hamming,"snapshot collar includes every terminal mismatch");
    File file(raw),initial(start_file);
    fprintf(file.p,"trial,round,link,tail,head,u0,u1,u2,u3,v0,v1,v2,v3\n");
    for (Edge e:collar) {
        fprintf(file.p,"0,1,%u,%u,%u",e.link,e.tail,e.head);
        quaternion(file.p,a[e.link]); quaternion(file.p,b[e.link]); fputc('\n',file.p);
    }
    fprintf(initial.p,"trial,round,seed,beta,mode,start,initial_link,initial_x0,initial_x1,initial_x2,initial_x3,initial_y0,initial_y1,initial_y2,initial_y3,initial_chord,terminal_raw_hamming,terminal_raw_chord\n");
    fprintf(initial.p,"0,1,%llu,%.17g,mixture,haar,%u",(unsigned long long)seed,beta,g.root);
    quaternion(initial.p,initial_x); quaternion(initial.p,initial_y);
    Q d{initial_x.a0-initial_y.a0,initial_x.a1-initial_y.a1,initial_x.a2-initial_y.a2,initial_x.a3-initial_y.a3};
    fprintf(initial.p,",%.17g,%u,%.17g\n",std::sqrt(norm_sq_host(d)),mismatch,raw_chord);
    file.flush(); initial.flush();
}

int main(int argc,char **argv) try {
    require(argc==5,"snapshot GEOMETRY COLLAR NEW_RAW_CSV NEW_START_CSV");
    Geometry g=read_geometry(argv[1]);
    snapshot(g,read_collar(argv[2],g),argv[3],argv[4]);
    return 0;
} catch (const std::exception &error) {
    std::fprintf(stderr,"GLUE6r snapshot failure: %s\n",error.what());
    return 1;
}
