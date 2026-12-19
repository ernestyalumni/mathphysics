// YM-N24B: repeated alternating O(3) HOTRG with complete multiplets.
// Fold the two contracted-vertical tensors into a factored Gram, then project
// both faces in slabs. Raw merges are materialized only for bounded controls.
#define YM_N24A_LIBRARY
#include "symmetric_a.cu"

namespace sym_b {
using namespace sym_a;
constexpr size_t chunk_bytes = size_t{8} << 20;
constexpr size_t raw_bytes = size_t{16} << 20;
constexpr size_t total_bytes = size_t{512} << 20;

struct Factored {
    Device gram, r2;
};
Factored factored_gram(const Tensor& t) {
    int dx=t.dx(), dy=t.dy(), n=dx*dx, m=dx*dy;
    size_t base=size_t(m)*m, square=size_t(n)*n;
    Device r1(base), r2(base), k(base), k1(base), k2(base);
    Device q(square), g(square);
    permute(t.values.ptr,r1.ptr,{dx,dx,dy,dy},{0,3,1,2});
    gemm_rm(false,true,m,m,m,r1.ptr,r1.ptr,k.ptr);
    permute(k.ptr,k1.ptr,{dx,dy,dx,dy},{0,2,1,3});
    permute(t.values.ptr,r2.ptr,{dx,dx,dy,dy},{0,2,1,3});
    gemm_rm(false,true,m,m,m,r2.ptr,r2.ptr,k.ptr);
    permute(k.ptr,k2.ptr,{dx,dy,dx,dy},{0,2,1,3});
    gemm_rm(false,true,n,n,dy*dy,k1.ptr,k2.ptr,q.ptr);
    permute(q.ptr,g.ptr,{dx,dx,dx,dx},{0,2,1,3});
    return {std::move(g),std::move(r2)};
}

Device stream_projection(const Tensor& t, const Device& r2, const Device& U,
                         int rank, int chunk) {
    int dx=t.dx(),dy=t.dy(),m=dx*dy,n=dx*dx;
    size_t slab=size_t(m)*m;
    Device a(size_t(chunk)*slab), b(size_t(chunk)*slab),
           ach(size_t(chunk)*n), dc(size_t(chunk)*dy*dy*rank);
    Device out(size_t(rank)*rank*dy*dy);
    for (int x=0; x<rank; x+=chunk) {
        int c=std::min(chunk,rank-x);
        gather_chunk<<<nblocks(size_t(c)*n),256>>>(U.ptr,ach.ptr,dx,rank,x,c);
        CK(cudaGetLastError());
        gemm_rm(false,false,c*dx,dx*dy*dy,dx,ach.ptr,t.values.ptr,a.ptr);
        permute(a.ptr,b.ptr,{c,dx,dx,dy,dy},{0,2,3,1,4});
        gemm_rm(false,false,c*dx*dy,dx*dy,dx*dy,b.ptr,r2.ptr,a.ptr);
        permute(a.ptr,b.ptr,{c,dx,dy,dx,dy},{0,2,4,1,3});
        gemm_rm(false,false,c*dy*dy,rank,n,b.ptr,U.ptr,dc.ptr);
        permute(dc.ptr,out.ptr+size_t(x)*rank*dy*dy,{c,dy,dy,rank},{0,3,1,2});
    }
    return out;
}

std::pair<double,double> raw_control(const Tensor& t,const Device& G,
                                    const Device& U,const Device& out,int rank) {
    int dx=t.dx(),dy=t.dy(),n=dx*dx;
    Device raw(size_t(n)*n*dy*dy), gram(size_t(n)*n);
    merged_kernel<<<nblocks(raw.size),256>>>(t.values.ptr,raw.ptr,dx,dy,raw.size);
    CK(cudaGetLastError());
    gemm_rm(false,true,n,n,n*dy*dy,raw.ptr,raw.ptr,gram.ptr);
    Device left(size_t(rank)*n*dy*dy);
    gemm_rm(true,false,rank,n*dy*dy,n,U.ptr,raw.ptr,left.ptr);
    auto projected=project_right(left,U,n,rank,dy);
    return {relative_difference(gram,G),relative_difference(projected,out)};
}

Tensor merge_vertical(const Tensor& t,int cap,int stage) {
    const int dx=t.dx(),dy=t.dy(),n=dx*dx;
    const size_t base=size_t(dx)*dx*dy*dy, square=size_t(n)*n;
    const size_t raw_size=square*dy*dy;
    const bool direct=raw_size*sizeof(double)<=raw_bytes;
    const int max_rank=std::min(cap,n);
    const int max_chunk=std::max<size_t>(1,std::min<size_t>(max_rank,chunk_bytes/(sizeof(double)*base)));
    // Includes both axes copies, factored work/basis/eigen buffers with margin,
    // and the bounded raw control. Host arithmetic is bounded separately.
    const size_t planned=sizeof(double)*(20*base+30*square
        +size_t(max_chunk)*(2*base+n+size_t(dy)*dy*max_rank)
        +8*size_t(max_rank)*max_rank*dy*dy+(direct?4*raw_size:0));
    if (planned>total_bytes || dx>24 || dy>24) fail("N24B buffer bound exceeded");
    auto fg=factored_gram(t);
    auto gram=fg.gram.read();
    double scale=norm(gram);
    if (!(scale>0) || !std::isfinite(scale)) fail("N24B invalid Gram scale");
    auto dense=eigen(gram,n,false).values;
    Coupling coupling(t.x);
    double cp_orth=orth_error(coupling.matrix,n,n);
    Device C(coupling.matrix),temp(square),B(square);
    gemm_rm(false,false,n,n,n,fg.gram.ptr,C.ptr,temp.ptr);
    gemm_rm(true,false,n,n,n,C.ptr,temp.ptr,B.ptr);
    auto b=B.read();
    auto inv=invariant_part(b,coupling);
    auto items=items_for(coupling,inv);
    auto spectrum=expanded_spectrum(items);
    auto choice=select(items,cap,n);
    auto u=make_isometry(coupling,items,choice);
    long double total=0;
    for (const auto& item:items) total+=item.weight();
    if (!(total>0)) fail("N24B invalid Gram weight");
    double eigerr=spectrum_error(dense,spectrum,scale);
    double uorth=orth_error(u.matrix,n,u.rank);
    double pres=projector_residual(coupling,u);
    const int chunk=std::min(u.rank,max_chunk);
    Device U(u.matrix);
    auto out=stream_projection(t,fg.r2,U,u.rank,chunk);
    std::pair<double,double> control{0,0};
    if (direct) control=raw_control(t,fg.gram,U,out,u.rank);
    bool pass=cp_orth<=gate && inv.residual<=gate && inv.offblock<=gate
       && inv.magnetic<=gate && eigerr<=gate && dense.front()>=-gate*scale
       && spectrum.front()>=-gate*scale && uorth<=gate && pres<=gate
       && (!direct || (control.first<=gate && control.second<=gate));
    std::cout<<"{\"type\":\"merge\",\"stage\":"<<stage<<",\"dx\":"<<dx
        <<",\"dy\":"<<dy<<",\"rank\":"<<u.rank<<",\"chunk\":"<<chunk
        <<",\"chunks\":"<<(u.rank+chunk-1)/chunk<<",\"planned_device_bytes\":"<<planned
        <<",\"raw_merge_bytes\":"<<raw_size*sizeof(double)
        <<",\"raw_control\":"<<(direct?"true":"false")
        <<",\"raw_gram_error\":"<<control.first<<",\"raw_projection_error\":"<<control.second
        <<",\"gram_scale\":"<<scale<<",\"dense_min\":"<<dense.front()
        <<",\"coupled_min\":"<<spectrum.front()<<",\"coupling_orth\":"<<cp_orth
        <<",\"invariant_residual\":"<<inv.residual<<",\"offblock\":"<<inv.offblock
        <<",\"magnetic\":"<<inv.magnetic<<",\"spectrum_error\":"<<eigerr
        <<",\"isometry_orth\":"<<uorth<<",\"projector_residual\":"<<pres
        <<",\"retained_fraction\":"<<double(choice.value/total)
        <<",\"discarded_fraction\":"<<double((total-choice.value)/total)
        <<",\"kept\":[";
    for (size_t i=0;i<u.desc.size();++i) {
        if (i) std::cout<<',';
        const auto& a=u.desc[i];
        std::cout<<'['<<a.j<<','<<a.parity<<']';
    }
    std::cout<<"],\"pass\":"<<(pass?"true":"false")<<"}\n";
    array(std::to_string(stage),"signed_factored_gram_spectrum",dense,1,n);
    std::cout.flush();
    if (!pass) fail("N24B structural gate failed");
    return Tensor(u.desc,t.y,std::move(out));
}

double normalize(Tensor& t) {
    double s=frob(t.values.ptr,t.values.size);
    if (!(s>0) || !std::isfinite(s)) fail("N24B invalid normalization");
    scal(t.values.ptr,t.values.size,1/s);
    return std::log(s);
}

std::vector<double> parity_eigen(const std::vector<double>& m,int n,
                                 const std::vector<int>& ids) {
    int r=ids.size();
    if (!r) return {};
    std::vector<double> b(size_t(r)*r);
    for (int i=0;i<r;++i) for(int j=0;j<r;++j) b[i*r+j]=m[ids[i]*n+ids[j]];
    return eigen(b,r,false).values;
}

void transfer(const Tensor& t,int stage,int bx,int by,double logscale,char dir) {
    int n=t.dy();
    Device M(size_t(n)*n);
    row_kernel<<<nblocks(M.size),256>>>(t.values.ptr,M.ptr,t.dx(),n,1,n);
    CK(cudaGetLastError());
    auto m=M.read();
    std::vector<int> parity, even, odd;
    for (const auto& a:t.y) for(int k=0;k<a.dim();++k) {
        (a.parity==1?even:odd).push_back(parity.size());
        parity.push_back(a.parity);
    }
    long double asym2=0,off2=0,z=0,z2=0;
    for (int i=0;i<n;++i) {
        z+=m[i*n+i];
        for(int j=0;j<n;++j) {
            long double a=m[i*n+j], b=m[j*n+i];
            asym2+=(a-b)*(a-b);
            if(parity[i]!=parity[j]) off2+=a*a;
            z2+=a*b;
        }
    }
    double s=norm(m);
    if (!(s>0) || !std::isfinite(s)) fail("invalid transfer norm");
    double asym=std::sqrt(asym2)/s, off=std::sqrt(off2)/s;
    auto full=eigen(m,n,false).values;
    auto e=parity_eigen(m,n,even), o=parity_eigen(m,n,odd);
    double v=e.empty()?0:e.back(), w=o.empty()?0:o.back();
    bool pos=asym<=gate && off<=gate && full.front()>=-gate*s;
    bool traces=pos && z>0 && z2>0 && z2<=z*z*(1+gate);
    bool odd_resolved=pos && v>0 && w>1e-14*s && w<=v*(1+gate)
         && std::abs(v-full.back())<=gate*s;
    std::cout<<"{\"type\":\"transfer\",\"stage\":"<<stage<<",\"direction\":\""<<dir
        <<"\",\"physical_width\":"<<bx<<",\"physical_period\":"<<by
        <<",\"n\":"<<n<<",\"norm\":"<<s<<",\"asym\":"<<asym<<",\"off_parity\":"<<off
        <<",\"signed_min\":"<<full.front()<<",\"even_top\":"<<v<<",\"odd_top\":"<<w
        <<",\"positive_resolved\":"<<(pos?"true":"false")
        <<",\"trace_resolved\":"<<(traces?"true":"false")
        <<",\"odd_resolved\":"<<(odd_resolved?"true":"false")
        <<",\"Z_normalized\":"<<double(z)<<",\"Z2_normalized\":"<<double(z2)
        <<",\"log_tensor_scale\":"<<logscale<<",\"log_Z\":";
    if (z>0) std::cout<<std::log(double(z))+logscale; else std::cout<<"null";
    std::cout<<",\"purity_cost\":";
    if (traces) std::cout<<2*std::log(double(z))-std::log(double(z2)); else std::cout<<"null";
    std::cout<<",\"odd_gap_per_site\":";
    if (odd_resolved) std::cout<<-std::log(std::min(1.0,w/v))/by; else std::cout<<"null";
    std::cout<<"}\n";
    std::string label=std::to_string(stage)+dir;
    array(label,"signed_transfer",full,1,n);
    array(label,"signed_even",e,1,e.size());
    array(label,"signed_odd",o,1,o.size());
    std::cout.flush();
}
} // namespace sym_b

int main(int argc,char** argv) {
    using namespace sym_b;
    std::cout<<std::setprecision(17);
    try {
        if (argc!=4) fail("usage: symmetric_b <beta> <ell> <cap>");
        double beta=std::stod(argv[1]);
        int ell=std::stoi(argv[2]),cap=std::stoi(argv[3]);
        if (!((beta==0.1&&ell==1)||((beta==1.2||beta==2.0)&&ell==2))
            || (cap!=8&&cap!=16&&cap!=24)) fail("unregistered N24B case");
        CB(cublasCreate(&g_cb)); CS(cusolverDnCreate(&g_cs));
        size_t free,total;
        CK(cudaMemGetInfo(&free,&total));
        std::cout<<"{\"type\":\"header\",\"beta\":"<<beta<<",\"ell\":"<<ell
            <<",\"cap\":"<<cap<<",\"free_device_bytes\":"<<free
            <<",\"max_planned\":"<<total_bytes<<"}\n";
        if (free<2*total_bytes) fail("insufficient device headroom");
        std::vector<double> initial;
        double orth;
        int d=(ell+1)*(ell+1);
        if (build_initial("o3",beta,ell,initial,orth)!=d||orth>gate) fail("initial gate");
        std::vector<Multiplet> desc;
        for (int j=0;j<=ell;++j) desc.push_back({j,j%2?-1:1});
        Tensor t(desc,desc,Device(initial));
        double logs=normalize(t);
        int bx=1,by=1;
        for (int stage=1;stage<=8;++stage) {
            if (stage%2) {
                t=merge_vertical(t,cap,stage);
                by*=2;
            } else {
                auto txy=exchange_axes(t);
                t=exchange_axes(merge_vertical(txy,cap,stage));
                bx*=2;
            }
            logs=2*logs+normalize(t);
            if (stage%2==0) {
                transfer(t,stage,bx,by,logs,'y');
                transfer(exchange_axes(t),stage,by,bx,logs,'x');
            }
        }
        std::cout<<"{\"type\":\"decision\",\"pass\":true}\n";
        CS(cusolverDnDestroy(g_cs)); CB(cublasDestroy(g_cb));
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        std::cout<<"{\"type\":\"decision\",\"pass\":false}\n";
        return 1;
    }
}
