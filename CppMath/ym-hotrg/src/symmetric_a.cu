// YM-N24A: full O(3) multiplets in alternating HOTRG, bounded exact-size pilot.
// The original N23 executable is unchanged. Reuse its initial quadrature and CUDA helpers.
// Build: nvcc -O3 -std=c++17 -arch=sm_86 symmetric_a.cu -lcublas -lcusolver -o symmetric_a
// Run: symmetric_a <beta> <ell=1|2> <cap=8|16|24|full> [--arrays]
// The optional arrays are JSONL flattened row-major Gram, coupling and isometry matrices.
#define main n23_reference_main
#include "hotrg.cu"
#undef main

#include <complex>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace sym_a {

constexpr double gate = 1e-10;
constexpr size_t array_limit = size_t{1} << 30;

void fail(const std::string& reason) {
    throw std::runtime_error(reason);
}

struct Device {
    double* ptr = nullptr;
    size_t size = 0;

    Device() = default;
    explicit Device(size_t count) : size(count) {
        if (sizeof(double) * count > array_limit) fail("array exceeds registered single-array limit");
        if (size) CK(cudaMalloc(&ptr, size * sizeof(double)));
    }
    explicit Device(const std::vector<double>& host) : Device(host.size()) {
        CK(cudaMemcpy(ptr, host.data(), size * sizeof(double), cudaMemcpyHostToDevice));
    }
    Device(const Device&) = delete;
    Device& operator=(const Device&) = delete;
    Device(Device&& other) noexcept : ptr(other.ptr), size(other.size) {
        other.ptr = nullptr;
        other.size = 0;
    }
    Device& operator=(Device&& other) noexcept {
        if (this != &other) {
            if (ptr) CK(cudaFree(ptr));
            ptr = other.ptr;
            size = other.size;
            other.ptr = nullptr;
            other.size = 0;
        }
        return *this;
    }
    ~Device() { if (ptr) CK(cudaFree(ptr)); }
    std::vector<double> read() const {
        std::vector<double> out(size);
        CK(cudaMemcpy(out.data(), ptr, size * sizeof(double), cudaMemcpyDeviceToHost));
        return out;
    }
    Device clone() const {
        Device copy(size);
        CK(cudaMemcpy(copy.ptr, ptr, size * sizeof(double), cudaMemcpyDeviceToDevice));
        return copy;
    }
};

struct Multiplet {
    int j;
    int parity;
    int dim() const { return 2 * j + 1; }
};

int dimension(const std::vector<Multiplet>& desc) {
    int n = 0;
    for (const auto& item : desc) n += item.dim();
    return n;
}

std::vector<int> offsets(const std::vector<Multiplet>& desc) {
    std::vector<int> result;
    int offset = 0;
    for (const auto& item : desc) {
        result.push_back(offset);
        offset += item.dim();
    }
    return result;
}

struct Tensor {
    std::vector<Multiplet> x, y;
    int dx() const { return dimension(x); }
    int dy() const { return dimension(y); }
    Device values;

    Tensor(std::vector<Multiplet> a, std::vector<Multiplet> b, Device v)
        : x(std::move(a)), y(std::move(b)), values(std::move(v)) {
        if (values.size != size_t(dx()) * dx() * dy() * dy())
            fail("tensor dimension mismatch");
    }
};

Tensor exchange_axes(const Tensor& t) {
    Device out(t.values.size);
    permute(t.values.ptr, out.ptr, {t.dx(), t.dx(), t.dy(), t.dy()}, {2, 3, 0, 1});
    return Tensor(t.y, t.x, std::move(out));
}

double norm(const std::vector<double>& values) {
    long double sq = 0;
    for (double value : values) sq += static_cast<long double>(value) * value;
    return std::sqrt(sq);
}

double orth_error(const std::vector<double>& a, int rows, int columns) {
    if ((int)a.size() != rows * columns || columns == 0) fail("bad isometry shape");
    long double sq = 0;
    for (int i = 0; i < columns; ++i) for (int j = 0; j < columns; ++j) {
        long double item = -(i == j);
        for (int k = 0; k < rows; ++k) item +=
            static_cast<long double>(a[k * columns + i]) * a[k * columns + j];
        sq += item * item;
    }
    return std::sqrt(sq / columns);
}

double relative_difference(const Device& a, const Device& b) {
    if (a.size != b.size) fail("shape mismatch in relative difference");
    Device diff = a.clone();
    const double minus_one = -1.0;
    CB(cublasDaxpy(g_cb, int(a.size), &minus_one, b.ptr, 1, diff.ptr, 1));
    return frob(diff.ptr, diff.size) / std::max(1e-300, frob(a.ptr, a.size));
}

long double factorial(int n) {
    if (n < 0) fail("negative factorial argument in CG coefficient");
    long double result = 1;
    for (int k = 2; k <= n; ++k) result *= k;
    return result;
}

double complex_cg(int a, int b, int j, int m, int n) {
    const int t = m + n;
    if (std::abs(t) > j || j < std::abs(a-b) || j > a+b) return 0;
    int low = std::max({0, b-j-m, a+n-j});
    int high = std::min({a+b-j, a-m, b+n});
    long double pref = (2*j+1) * factorial(j+a-b) * factorial(j-a+b) * factorial(a+b-j);
    pref *= factorial(j+t) * factorial(j-t) * factorial(a-m) * factorial(a+m)
        * factorial(b-n) * factorial(b+n);
    pref = std::sqrt(pref / factorial(a+b+j+1));
    long double sum = 0;
    for (int k = low; k <= high; ++k) {
        long double denom = factorial(k) * factorial(a+b-j-k) * factorial(a-m-k)
            * factorial(b+n-k) * factorial(j-b+m+k) * factorial(j-a-n+k);
        sum += (k % 2 ? -1.0L : 1.0L) / denom;
    }
    return double(pref * sum);
}

using Complex = std::complex<double>;

// U[complex m,real m]: standard Condon–Shortley complex harmonics to the
// N23 real tesseral phases. In the N23 initial basis P_l^m has no (-1)^m.
std::vector<Complex> real_basis(int j) {
    const int d = 2*j+1;
    std::vector<Complex> u(d*d);
    u[j*d+j] = 1;
    for (int k = 1; k <= j; ++k) {
        const double phase = k % 2 ? -1.0 : 1.0;
        const double a = phase / std::sqrt(2.0);
        u[(j+k)*d+j+k] = a;
        u[(j-k)*d+j+k] = phase*a;
        u[(j+k)*d+j-k] = Complex(0,-a);
        u[(j-k)*d+j-k] = Complex(0,phase*a);
    }
    return u;
}

std::vector<double> real_cg(int a, int b, int j) {
    const int da=2*a+1, db=2*b+1, dj=2*j+1;
    auto ua=real_basis(a), ub=real_basis(b), uj=real_basis(j);
    std::vector<double> result(da*db*dj);
    const Complex phase = (a+b-j)%2 ? Complex(0,-1) : Complex(1,0);
    // (U_a^* tensor U_b^*) CG U_j; the phase completes the real form.
    for (int ra=0; ra<da; ++ra) for (int rb=0; rb<db; ++rb) for (int rj=0; rj<dj; ++rj) {
        Complex sum=0;
        for (int m=-a; m<=a; ++m) for (int n=-b; n<=b; ++n) {
            const int t=m+n;
            if (std::abs(t)>j) continue;
            sum += std::conj(ua[(m+a)*da+ra]) * std::conj(ub[(n+b)*db+rb])
                * complex_cg(a,b,j,m,n) * uj[(t+j)*dj+rj];
        }
        sum *= phase;
        if (std::abs(sum.imag()) > 1e-12) fail("nonreal Clebsch-Gordan coefficient");
        result[(ra*db+rb)*dj+rj] = sum.real();
    }
    return result;
}

struct Group {
    Multiplet label;
    int first;
    std::vector<std::pair<int,int>> pairs;

    int magnetic() const { return label.dim(); }
    int count() const { return int(pairs.size()); }
};

struct Coupling {
    int n;
    std::vector<Group> groups;
    std::vector<double> matrix;  // row-major product indices by coupled indices

    explicit Coupling(const std::vector<Multiplet>& legs) {
        const int side = dimension(legs);
        n = side*side;
        matrix.assign(n*n,0);
        std::map<std::pair<int,int>,std::vector<std::pair<int,int>>> by_label;
        for (int a=0; a<(int)legs.size(); ++a) for (int b=0; b<(int)legs.size(); ++b)
            for (int j=std::abs(legs[a].j-legs[b].j); j<=legs[a].j+legs[b].j; ++j)
                by_label[{j,legs[a].parity*legs[b].parity}].push_back({a,b});
        auto off=offsets(legs);
        int first=0;
        for (const auto& entry : by_label) {
            auto key=entry.first;
            Group group{{key.first,key.second},first,entry.second};
            const int dj=group.magnetic();
            for (int copy=0; copy<group.count(); ++copy) {
                auto [a,b]=group.pairs[copy];
                const int da=legs[a].dim(), db=legs[b].dim();
                auto c=real_cg(legs[a].j,legs[b].j,group.label.j);
                for (int ma=0; ma<da; ++ma) for (int mb=0; mb<db; ++mb) {
                    int row=(off[a]+ma)*side+off[b]+mb;
                    for (int m=0; m<dj; ++m)
                        matrix[row*n+first+copy*dj+m]=c[(ma*db+mb)*dj+m];
                }
            }
            first += group.count()*dj;
            groups.push_back(std::move(group));
        }
        if (first != n) fail("coupled basis is incomplete");
    }
};

struct Invariant {
    std::vector<std::vector<double>> blocks;
    double residual, offblock, magnetic;
};

Invariant invariant_part(const std::vector<double>& b, const Coupling& coupling) {
    int n=coupling.n;
    Invariant result;
    std::vector<double> reconstructed(n*n);
    std::vector<bool> allowed(n*n,false);
    for (const auto& group : coupling.groups) {
        int d=group.magnetic(), r=group.count(), base=group.first;
        std::vector<double> block(r*r);
        for (int a=0; a<r; ++a) for (int c=0; c<r; ++c) {
            long double mean=0;
            for (int m=0; m<d; ++m) mean += b[(base+a*d+m)*n+base+c*d+m];
            block[a*r+c]=mean/d;
            for (int m=0; m<d; ++m) {
                size_t pos=size_t(base+a*d+m)*n+base+c*d+m;
                reconstructed[pos]=block[a*r+c];
                allowed[pos]=true;
            }
        }
        result.blocks.push_back(std::move(block));
    }
    long double off=0, mag=0, total=0;
    for (int k=0; k<n*n; ++k) {
        double v=b[k]-reconstructed[k];
        total += static_cast<long double>(b[k])*b[k];
        (allowed[k] ? mag : off) += static_cast<long double>(v)*v;
    }
    double denominator=std::max(1e-300, double(std::sqrt(total)));
    result.offblock=std::sqrt(off)/denominator;
    result.magnetic=std::sqrt(mag)/denominator;
    result.residual=std::sqrt(off+mag)/denominator;
    return result;
}

std::vector<double> symmetrized(std::vector<double> matrix, int n) {
    for (int i=0; i<n; ++i) for (int j=0; j<i; ++j)
        matrix[i*n+j]=matrix[j*n+i]=(matrix[i*n+j]+matrix[j*n+i])*0.5;
    return matrix;
}

struct Eigensystem {
    std::vector<double> values;
    std::vector<double> vectors; // column-major returned by cuSOLVER
};

Eigensystem eigen(std::vector<double> input, int n, bool vectors) {
    Device A(symmetrized(std::move(input),n));
    Eigensystem result;
    syevd(A.ptr,n,result.values);
    if (vectors) result.vectors=A.read();
    return result;
}

struct Item {
    size_t group;
    int eigen_index;
    Multiplet label;
    double value;
    std::vector<double> coeff;

    long double weight() const {
        return static_cast<long double>(label.dim())*std::max(value,0.0);
    }
};

std::vector<Item> items_for(const Coupling& coupling, const Invariant& inv) {
    std::vector<Item> items;
    for (size_t gi=0; gi<coupling.groups.size(); ++gi) {
        const auto& group=coupling.groups[gi];
        int r=group.count();
        auto e=eigen(inv.blocks[gi],r,true);
        for (int k=r-1; k>=0; --k) {
            Item item{gi,r-1-k,group.label,e.values[k],{}};
            for (int copy=0; copy<r; ++copy) item.coeff.push_back(e.vectors[copy+r*k]);
            items.push_back(std::move(item));
        }
    }
    return items;
}

std::vector<double> expanded_spectrum(const std::vector<Item>& items) {
    std::vector<double> result;
    for (const auto& item : items)
        result.insert(result.end(),item.label.dim(),item.value);
    std::sort(result.begin(),result.end());
    return result;
}

double spectrum_error(const std::vector<double>& lhs, const std::vector<double>& rhs, double scale) {
    if (lhs.size()!=rhs.size()) fail("spectral dimensions differ");
    double error=0;
    for (size_t i=0; i<lhs.size(); ++i) error=std::max(error,std::abs(lhs[i]-rhs[i]));
    return error/std::max(1e-300,scale);
}

struct Choice {
    bool valid=false;
    long double value=0;
    std::vector<int> items;
};

Choice select(const std::vector<Item>& items, int cap, int full) {
    if (cap>=full) {
        Choice c; c.valid=true;
        for (int i=0; i<(int)items.size(); ++i) {
            c.items.push_back(i);
            c.value+=items[i].weight();
        }
        return c;
    }
    std::vector<Choice> dp(cap+1);
    dp[0].valid=true;
    for (int i=0; i<(int)items.size(); ++i) {
        int cost=items[i].label.dim();
        for (int j=cap; j>=cost; --j) {
            if (!dp[j-cost].valid) continue;
            Choice c=dp[j-cost]; c.items.push_back(i);
            c.value+=items[i].weight();
            if (!dp[j].valid || c.value>dp[j].value ||
                (c.value==dp[j].value && c.items<dp[j].items))
                dp[j]=std::move(c);
        }
    }
    int best=0;
    for (int j=1; j<=cap; ++j)
        if (dp[j].valid && dp[j].value>dp[best].value) best=j;
    if (dp[best].items.empty()) fail("rank cap keeps no positive multiplet");
    return dp[best];
}

struct Isometry {
    std::vector<Multiplet> desc;
    std::vector<double> matrix;
    int rank;
};

Isometry make_isometry(const Coupling& coupling, const std::vector<Item>& items, const Choice& choice) {
    Isometry result;
    for (int i : choice.items) result.desc.push_back(items[i].label);
    result.rank=dimension(result.desc);
    const int n=coupling.n, kept=result.rank;
    result.matrix.assign(n*kept,0);
    int out=0;
    for (int idx : choice.items) {
        const auto& item=items[idx];
        const auto& group=coupling.groups[item.group];
        int d=group.magnetic();
        for (int row=0; row<n; ++row) for (int m=0; m<d; ++m) {
            long double entry=0;
            for (int copy=0; copy<group.count(); ++copy)
                entry += item.coeff[copy] * coupling.matrix[row*n+group.first+copy*d+m];
            result.matrix[row*kept+out+m]=entry;
        }
        out+=d;
    }
    return result;
}

double projector_residual(const Coupling& coupling, const Isometry& u) {
    const int n=coupling.n, r=u.rank;
    std::vector<double> rotated(n*r,0), p(n*n,0);
    for (int i=0; i<n; ++i) for (int j=0; j<r; ++j)
        for (int k=0; k<n; ++k)
            rotated[i*r+j]+=coupling.matrix[k*n+i]*u.matrix[k*r+j];
    for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
        for (int k=0; k<r; ++k) p[i*n+j]+=rotated[i*r+k]*rotated[j*r+k];
    return invariant_part(p,coupling).residual;
}

double split_control(const Coupling& coupling) {
    for (const auto& group : coupling.groups) if (group.magnetic()>1) {
        std::vector<double> p(coupling.n*coupling.n,0);
        p[group.first*coupling.n+group.first]=1.0;
        return invariant_part(p,coupling).residual;
    }
    fail("split control has no nontrivial magnetic multiplet");
    return 0;
}

std::pair<double,double> rotation_control(const Coupling& coupling,
    const std::vector<double>& b, const std::vector<double>& spectrum, double scale) {
    int n=coupling.n;
    for (const auto& group : coupling.groups) if (group.count()>=2) {
        std::vector<double> rotated=b;
        double c=std::cos(0.37), s=std::sin(0.37);
        // R has the same two-copy rotation for every magnetic index.
        for (int m=0; m<group.magnetic(); ++m) {
            int i=group.first+m, j=i+group.magnetic();
            for (int k=0; k<n; ++k) {
                double a=rotated[k*n+i], z=rotated[k*n+j];
                rotated[k*n+i]=c*a+s*z; rotated[k*n+j]=-s*a+c*z;
            }
            for (int k=0; k<n; ++k) {
                double a=rotated[i*n+k], z=rotated[j*n+k];
                rotated[i*n+k]=c*a+s*z; rotated[j*n+k]=-s*a+c*z;
            }
        }
        auto inv=invariant_part(rotated,coupling);
        auto e=expanded_spectrum(items_for(coupling,inv));
        return {inv.residual,spectrum_error(e,spectrum,scale)};
    }
    fail("rotation control has no repeated multiplicity");
    return {0,0};
}

// The explicit merged tensor gives an independent contraction order from N23's
// factored Gram formula and can be fully reconstructed in the pilot.
__global__ void merged_kernel(const double* t, double* out, int dx, int dy, long long total) {
    int nq=dx*dx;
    for (long long pos=blockIdx.x*(long long)blockDim.x+threadIdx.x; pos<total;
         pos+=gridDim.x*(long long)blockDim.x) {
        long long r=pos;
        int yp=r%dy; r/=dy;
        int y=r%dy; r/=dy;
        int right=r%nq; r/=nq;
        int left=r;
        int a=left/dx,b=left%dx,c=right/dx,d=right%dx;
        double sum=0;
        for (int k=0; k<dy; ++k)
            sum+=t[(((long long)a*dx+c)*dy+y)*dy+k]
                *t[(((long long)b*dx+d)*dy+k)*dy+yp];
        out[pos]=sum;
    }
}

__global__ void project_right_kernel(const double* left, const double* u, double* out,
    int old, int kept, int dy, long long total) {
    int ydim=dy*dy;
    for (long long pos=blockIdx.x*(long long)blockDim.x+threadIdx.x; pos<total;
         pos+=gridDim.x*(long long)blockDim.x) {
        int y=pos%ydim;
        long long r=pos/ydim;
        int cols=r%kept, rows=r/kept;
        double sum=0;
        for (int k=0; k<old; ++k)
            sum+=left[((long long)rows*old+k)*ydim+y]*u[k*kept+cols];
        out[pos]=sum;
    }
}

Device project_right(const Device& left, const Device& u, int n, int kept, int dy) {
    Device out(size_t(kept)*kept*dy*dy);
    project_right_kernel<<<nblocks(out.size),256>>>(left.ptr,u.ptr,out.ptr,n,kept,dy,out.size);
    CK(cudaGetLastError());
    return out;
}

double reconstruct_error(const Device& compressed,const Device& raw,const Device& u,const Device& ut,
    int n,int dy) {
    Device left(size_t(n)*n*dy*dy);
    gemm_rm(false,false,n,n*dy*dy,n,u.ptr,compressed.ptr,left.ptr);
    Device reconstructed=project_right(left,ut,n,n,dy);
    return relative_difference(raw,reconstructed);
}

void array(const std::string& name,const std::string& field,const std::vector<double>& values,
    int rows,int cols) {
    std::cout<<"{\"type\":\"array\",\"case\":\""<<name<<"\",\"field\":\""<<field
        <<"\",\"rows\":"<<rows<<",\"cols\":"<<cols<<",\"values\":[";
    for (size_t i=0; i<values.size(); ++i) {
        if (i) std::cout<<",";
        std::cout<<values[i];
    }
    std::cout<<"]}\n";
}

struct MergeResult {
    Tensor tensor;
    bool pass;
};

MergeResult merge_vertical_a(const Tensor& t,int cap,const std::string& name,bool arrays) {
    int dx=t.dx(),dy=t.dy(),n=dx*dx;
    size_t raw_size=size_t(n)*n*dy*dy;
    size_t keep=std::min(n,cap);
    size_t planned=(4*raw_size+size_t(keep)*n*dy*dy+size_t(keep)*keep*dy*dy+20*size_t(n)*n)*sizeof(double);
    // Conservative buffer bound covers the full reconstruction controls.
    if (planned>array_limit) fail("pilot bound exceeds 1 GiB");
    std::cout<<"{\"type\":\"allocation\",\"case\":\""<<name<<"\",\"planned_bytes\":"<<planned<<"}\n";

    Device raw(raw_size);
    merged_kernel<<<nblocks(raw.size),256>>>(t.values.ptr,raw.ptr,dx,dy,raw.size);
    CK(cudaGetLastError());
    Device G(size_t(n)*n);
    gemm_rm(false,true,n,n,n*dy*dy,raw.ptr,raw.ptr,G.ptr);
    auto gram=G.read();
    double scale=norm(gram);
    if (!(scale>0) || !std::isfinite(scale)) fail("nonpositive or nonfinite Gram scale");
    auto dense=eigen(gram,n,false).values;

    Coupling coupling(t.x);
    double coupling_orth=orth_error(coupling.matrix,n,n);
    Device C(coupling.matrix),temp(size_t(n)*n),B(size_t(n)*n);
    gemm_rm(false,false,n,n,n,G.ptr,C.ptr,temp.ptr);
    gemm_rm(true,false,n,n,n,C.ptr,temp.ptr,B.ptr);
    auto b=B.read();
    auto inv=invariant_part(b,coupling);
    auto items=items_for(coupling,inv);
    auto coupled=expanded_spectrum(items);
    double eigerr=spectrum_error(dense,coupled,scale);
    auto control=rotation_control(coupling,b,coupled,scale);
    double split=split_control(coupling);
    auto choice=select(items,cap,n);
    auto u=make_isometry(coupling,items,choice);
    double uorth=orth_error(u.matrix,n,u.rank);
    double pres=projector_residual(coupling,u);
    long double total_weight=0,once=0;
    for (const auto& item : items) {
        total_weight+=item.weight();
        once+=std::max(item.value,0.0);
    }
    double missing=std::abs(total_weight-once)/std::max(1e-300,double(total_weight));
    Device U(u.matrix), left(size_t(u.rank)*n*dy*dy);
    gemm_rm(true,false,u.rank,n*dy*dy,n,U.ptr,raw.ptr,left.ptr);
    Device out=project_right(left,U,n,u.rank,dy);

    double reconstruct=0,wrong_reconstruct=0,transpose_difference=0;
    bool tested_reconstruction=false;
    if (u.rank==n) {
        tested_reconstruction=true;
        Device UT(size_t(n)*n);
        permute(U.ptr,UT.ptr,{n,n},{1,0});
        reconstruct=reconstruct_error(out,raw,U,UT,n,dy);
        transpose_difference=relative_difference(U,UT);
        {
            Device bad=project_right(left,UT,n,n,dy);
            wrong_reconstruct=reconstruct_error(bad,raw,U,UT,n,dy);
        }
    }
    bool pass=coupling_orth<=gate && inv.residual<=gate && inv.offblock<=gate
        && inv.magnetic<=gate && eigerr<=gate && dense.front()>=-gate*scale
        && coupled.front()>=-gate*scale && uorth<=gate && pres<=gate
        && control.first<=gate && control.second<=gate && split>0.1 && missing>1e-12
        && (!tested_reconstruction || (reconstruct<=gate && wrong_reconstruct>1e-8));
    std::cout<<"{\"type\":\"merge\",\"case\":\""<<name<<"\",\"dx\":"<<dx
        <<",\"dy\":"<<dy<<",\"cap\":"<<cap<<",\"rank\":"<<u.rank
        <<",\"gram_norm\":"<<scale<<",\"total_weight\":"<<double(total_weight)
        <<",\"retained_weight\":"<<double(choice.value)
        <<",\"discarded_weight\":"<<double(total_weight-choice.value)
        <<",\"retained_fraction\":"<<double(choice.value/total_weight)
        <<",\"coupling_orth\":"<<coupling_orth<<",\"block_residual\":"<<inv.residual
        <<",\"offblock_residual\":"<<inv.offblock<<",\"magnetic_residual\":"<<inv.magnetic
        <<",\"spectrum_error\":"<<eigerr<<",\"dense_min\":"<<dense.front()
        <<",\"isometry_orth\":"<<uorth<<",\"projector_residual\":"<<pres
        <<",\"rotated_residual\":"<<control.first<<",\"rotated_spectrum_error\":"<<control.second
        <<",\"split_control\":"<<split<<",\"missing_weight_control\":"<<missing
        <<",\"reconstruction_tested\":"<<(tested_reconstruction?"true":"false")
        <<",\"reconstruct_error\":"<<reconstruct<<",\"wrong_right_transpose_error\":"<<wrong_reconstruct
        <<",\"isometry_transpose_difference\":"<<transpose_difference
        <<",\"scale\":"<<1<<",\"pass\":"<<(pass?"true":"false")<<"}\n";
    std::vector<bool> selected(items.size(),false);
    for (int idx : choice.items) selected[idx]=true;
    for (size_t i=0; i<items.size(); ++i) {
        const auto& item=items[i];
        std::cout<<"{\"type\":\"multiplet\",\"case\":\""<<name<<"\",\"item\":"<<i
            <<",\"J\":"<<item.label.j<<",\"parity\":"<<item.label.parity
            <<",\"index\":"<<item.eigen_index<<",\"eig\":"<<item.value
            <<",\"cost\":"<<item.label.dim()<<",\"kept\":"<<(selected[i]?"true":"false")<<"}\n";
    }
    array(name,"dense_gram_spectrum",dense,1,n);
    if (arrays) {
        array(name,"gram",gram,n,n);
        array(name,"coupling",coupling.matrix,n,n);
        array(name,"isometry",u.matrix,n,u.rank);
    }
    return {Tensor(u.desc,t.y,std::move(out)),pass};
}

MergeResult merge_horizontal_a(const Tensor& t,int cap,const std::string& name,bool arrays) {
    auto swapped=exchange_axes(t);
    auto merged=merge_vertical_a(swapped,cap,name,arrays);
    return {exchange_axes(merged.tensor),merged.pass};
}

// Periodic row transfer for width one (exact blocked trace control) or two.
// Keep the actual transfer for the trace powers; symmetrize only for spectrum.
__global__ void row_kernel(const double* t,double* out,int dx,int dy,int width,int n) {
    long long total=(long long)n*n;
    for (long long pos=blockIdx.x*(long long)blockDim.x+threadIdx.x; pos<total;
         pos+=gridDim.x*(long long)blockDim.x) {
        int i=pos/n,j=pos%n;
        double sum=0;
        if (width==1) {
            for (int a=0; a<dx; ++a)
                sum+=t[(((long long)a*dx+a)*dy+i)*dy+j];
        } else {
            int i1=i/dy,i2=i%dy,j1=j/dy,j2=j%dy;
            for (int a=0; a<dx; ++a) for (int b=0; b<dx; ++b)
                sum+=t[(((long long)a*dx+b)*dy+i1)*dy+j1]
                    *t[(((long long)b*dx+a)*dy+i2)*dy+j2];
        }
        out[pos]=sum;
    }
}

double trace_power(Device matrix,int n,int p) {
    if (p==1) {
        auto a=matrix.read();
        long double tr=0;
        for (int i=0; i<n; ++i) tr+=a[i*n+i];
        return double(tr);
    }
    if (p!=2 && p!=4) fail("pilot trace power undefined");
    if (p==4) {
        Device m2(size_t(n)*n);
        gemm_rm(false,false,n,n,n,matrix.ptr,matrix.ptr,m2.ptr);
        matrix=std::move(m2);
    }
    auto a=matrix.read();
    long double tr=0;
    for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
        tr+=static_cast<long double>(a[i*n+j])*a[j*n+i];
    return double(tr);
}

double partition(const Tensor& t,int width,int height,const std::string& name,int phys_y) {
    if (width<1 || width>2) fail("pilot width outside 1..2");
    int dx=t.dx(),dy=t.dy(),n=width==1?dy:dy*dy;
    Device M(size_t(n)*n);
    row_kernel<<<nblocks(M.size),256>>>(t.values.ptr,M.ptr,dx,dy,width,n);
    CK(cudaGetLastError());
    auto matrix=M.read();
    long double asym2=0;
    for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) {
        double v=matrix[i*n+j]-matrix[j*n+i];
        asym2+=static_cast<long double>(v)*v;
    }
    double asym=std::sqrt(asym2)/std::max(1e-300,norm(matrix));
    double Z=trace_power(std::move(M),n,height);
    auto spec=eigen(matrix,n,false).values;
    std::cout<<"{\"type\":\"trace\",\"case\":\""<<name<<"\",\"physical_x\":2,\"physical_y\":"<<phys_y
        <<",\"width_blocks\":"<<width<<",\"height_blocks\":"<<height
        <<",\"transfer_dim\":"<<n<<",\"asym\":"<<asym
        <<",\"Z\":"<<Z<<",\"scale\":1}\n";
    array(name+"-2x"+std::to_string(phys_y),"signed_transfer_spectrum",spec,1,n);
    return Z;
}

struct Traces { double z22,z24; };

Traces traces(const Tensor& t,int bx,int by,const std::string& name) {
    if (2%bx || 2%by || 4%by) fail("pilot geometry mismatch");
    return {partition(t,2/bx,2/by,name,2),partition(t,2/bx,4/by,name,4)};
}

bool compare_traces(const std::string& name,const Traces& observed,const Traces& initial,
    bool full) {
    double r22=observed.z22/initial.z22,r24=observed.z24/initial.z24;
    bool pass=std::isfinite(r22)&&std::isfinite(r24)
        && (!full || (std::abs(r22-1)<=gate && std::abs(r24-1)<=gate));
    std::cout<<"{\"type\":\"trace_ratio\",\"case\":\""<<name
        <<"\",\"ratio22\":"<<r22<<",\"ratio24\":"<<r24
        <<",\"uncompressed\":"<<(full?"true":"false")<<",\"pass\":"<<(pass?"true":"false")<<"}\n";
    return pass;
}

} // namespace sym_a

#ifndef YM_N24A_LIBRARY
int main(int argc,char** argv) {
    using namespace sym_a;
    std::cout<<std::setprecision(17);
    try {
        if (argc<4 || argc>5) fail("usage: symmetric_a <beta> <ell> <cap|full> [--arrays]");
        double beta=std::stod(argv[1]);
        int ell=std::stoi(argv[2]);
        if ((ell!=1&&ell!=2) || (beta!=0.1&&beta!=0.3&&beta!=0.8&&beta!=1.2))
            fail("outside registered pilot parameter set");
        int D=(ell+1)*(ell+1);
        int cap=std::string(argv[3])=="full"?D*D:std::stoi(argv[3]);
        if (cap!=8&&cap!=16&&cap!=24&&cap!=D*D) fail("unregistered cap");
        bool arrays=argc==5 && std::string(argv[4])=="--arrays";
        if (argc==5&&!arrays) fail("unrecognized fifth argument");
        CB(cublasCreate(&g_cb)); CS(cusolverDnCreate(&g_cs));
        size_t freeb,totalb;
        CK(cudaMemGetInfo(&freeb,&totalb));
        std::cout<<"{\"type\":\"header\",\"beta\":"<<beta<<",\"ell\":"<<ell<<",\"cap\":"<<cap
            <<",\"D\":"<<D<<",\"free_device_bytes\":"<<freeb<<",\"total_device_bytes\":"<<totalb<<"}\n";
        std::vector<double> init;
        double orth;
        if (build_initial("o3",beta,ell,init,orth)!=D) fail("wrong initial dimension");
        std::vector<Multiplet> desc;
        for (int j=0; j<=ell; ++j) desc.push_back({j,j%2?-1:1});
        Tensor t(desc,desc,Device(init));
        bool full=cap>=D*D;
        bool pass=orth<=gate;
        std::cout<<"{\"type\":\"initial\",\"orth_error\":"<<orth<<",\"scale\":1}\n";
        if (arrays) array("initial","tensor",init,D*D,D*D);
        auto orig=traces(t,1,1,"initial");
        // Start with either direction; release each chain before its counterpart.
        for (int dir=0; dir<2; ++dir) {
            std::string label=dir==0?"v":"h";
            auto first=dir==0?merge_vertical_a(t,cap,label,arrays):
                merge_horizontal_a(t,cap,label,arrays);
            pass=first.pass&&pass;
            pass=compare_traces(label,traces(first.tensor,dir==0?1:2,dir==0?2:1,label),orig,full)&&pass;
            std::cout.flush();
            if (!pass) fail("first merge gate failed");
            if (full && ell==2) {
                std::cout<<"{\"type\":\"skip\",\"case\":\""<<label<<"-alternate\",\"reason\":\"full ell=2 cycle outside bounded pilot\"}\n";
                continue;
            }
            std::string alternate=dir==0?"vh":"hv";
            auto second=dir==0?merge_horizontal_a(first.tensor,cap,alternate,arrays):
                merge_vertical_a(first.tensor,cap,alternate,arrays);
            pass=second.pass&&pass;
            pass=compare_traces(alternate,traces(second.tensor,2,2,alternate),orig,full)&&pass;
            std::cout.flush();
            if (!pass) fail("alternate merge gate failed");
        }
        std::cout<<"{\"type\":\"decision\",\"pass\":true}\n";
        CS(cusolverDnDestroy(g_cs));
        CB(cublasDestroy(g_cb));
        return 0;
    } catch (const std::exception& error) {
        std::cerr<<"N24A failure: "<<error.what()<<'\n';
        std::cout<<"{\"type\":\"decision\",\"pass\":false}\n";
        return 1;
    }
}

#endif
