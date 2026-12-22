// CUDA C++ path for SU(2) Wilson updates (roadmap T13). C ABI only; Rust calls it through src/cuda.rs.
//
// Mirrors src/philox.rs, src/su2.rs and Lattice::staple/sweep_with in src/wilson.rs operation for
// operation: the same Philox4x32-10 stream keyed by (seed, sweep, link, replica), the same staple
// summation order, the same quaternion product formula. Compile with -fmad=false so that products
// round as on the CPU. Device log/cos may differ from glibc in the last bit, which can flip a rare
// accept decision; tests therefore count differing links rather than require bitwise identity.

#include "su2_device.cuh"

// ---- lattice ---------------------------------------------------------------------------------------
// nb[(site * d + dir) * 2 + forward] = neighbour site; links[site * d + dir].
__global__ void update_class(Q *links, const int *nb, const int *class_links, const double *plaquette_sign,
                             int count, int d, int kind, double beta, uint64_t seed, uint32_t sweep, uint32_t replica) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    int link = class_links[i];
    int site = link / d, mu = link % d;
    int x_mu = nb[(site * d + mu) * 2 + 1];
    Q w{0.0, 0.0, 0.0, 0.0};
    for (int nu = 0; nu < d; ++nu) {
        if (nu == mu) continue;
        int x_nu = nb[(site * d + nu) * 2 + 1];
        int x_mnu = nb[(site * d + nu) * 2 + 0];
        int x_mu_mnu = nb[(x_mu * d + nu) * 2 + 0];
        Q up = qmul(qmul(links[x_mu * d + nu], qconj(links[x_nu * d + mu])), qconj(links[site * d + nu]));
        Q down = qmul(qmul(qconj(links[x_mu_mnu * d + nu]), qconj(links[x_mnu * d + mu])), links[x_mnu * d + nu]);
        if (plaquette_sign) {
            // Torus::plaquette_index: planes are in lexicographic order within each site.
            int first = min(mu, nu), second = max(mu, nu);
            int plane = first * (2 * d - first - 1) / 2 + (second - first - 1);
            size_t plane_count = d * (d - 1) / 2;
            up = qscale(up, plaquette_sign[site * plane_count + plane]);
            down = qscale(down, plaquette_sign[x_mnu * plane_count + plane]);
        }
        w = qadd(qadd(w, up), down);
    }
    if (kind == 0) {
        Stream s; stream_init(s, seed, sweep, (uint32_t)link, replica);
        links[link] = heat_bath(w, beta, s);
    } else {
        links[link] = overrelax(links[link], w);
    }
}

// Sum of a0 over all plaquettes; one thread per site, double atomics (sm_60+). Summation order varies,
// so the result can differ from the CPU in the last bits; it never feeds back into the Markov chain.
__global__ void plaquette_sum(const Q *links, const int *nb, int n_sites, int d, double *out) {
    int site = blockIdx.x * blockDim.x + threadIdx.x;
    if (site >= n_sites) return;
    double s = 0.0;
    for (int mu = 0; mu < d; ++mu) {
        int x_mu = nb[(site * d + mu) * 2 + 1];
        for (int nu = mu + 1; nu < d; ++nu) {
            int x_nu = nb[(site * d + nu) * 2 + 1];
            Q p = qmul(qmul(qmul(links[site * d + mu], links[x_mu * d + nu]), qconj(links[x_nu * d + mu])), qconj(links[site * d + nu]));
            s += p.a0;
        }
    }
    atomicAdd(out, s);
}

struct Handle {
    int n_links, d, n_classes;
    Q *links; int *nb; int *class_links;
    double *plaquette_sign;
    int *offsets; // host copy, n_classes + 1
};

extern "C" {

void lg_cuda_free(void *hp);

// Returns 0 on success, a CUDA error code otherwise.
int lg_cuda_init(int n_sites, int d, const int *nb, const int *class_links, const int *offsets, int n_classes,
                 const double *plaquette_sign, void **out) {
    Handle *h = (Handle *)calloc(1, sizeof(Handle));
    if (!h) return (int)cudaErrorMemoryAllocation;
    h->n_links = n_sites * d; h->d = d; h->n_classes = n_classes;
    h->offsets = (int *)malloc(sizeof(int) * (n_classes + 1));
    if (!h->offsets) {
        free(h);
        return (int)cudaErrorMemoryAllocation;
    }
    for (int c = 0; c <= n_classes; ++c) h->offsets[c] = offsets[c];
    cudaError_t e;
    size_t nb_bytes = sizeof(int) * n_sites * d * 2;
    size_t class_bytes = sizeof(int) * offsets[n_classes];
    if ((e = cudaMalloc(&h->links, sizeof(Q) * h->n_links)) ||
        (e = cudaMalloc(&h->nb, nb_bytes)) ||
        (e = cudaMalloc(&h->class_links, class_bytes)) ||
        (e = cudaMemcpy(h->nb, nb, nb_bytes, cudaMemcpyHostToDevice)) ||
        (e = cudaMemcpy(h->class_links, class_links, class_bytes, cudaMemcpyHostToDevice))) {
        lg_cuda_free(h);
        return (int)e;
    }
    if (plaquette_sign && d > 1) {
        size_t sign_bytes = sizeof(double) * n_sites * (d * (d - 1) / 2);
        if ((e = cudaMalloc(&h->plaquette_sign, sign_bytes)) ||
            (e = cudaMemcpy(h->plaquette_sign, plaquette_sign, sign_bytes, cudaMemcpyHostToDevice))) {
            lg_cuda_free(h);
            return (int)e;
        }
    }
    *out = h;
    return 0;
}

int lg_cuda_upload(void *hp, const double *links) {
    Handle *h = (Handle *)hp;
    return (int)cudaMemcpy(h->links, links, sizeof(Q) * h->n_links, cudaMemcpyHostToDevice);
}

int lg_cuda_download(void *hp, double *links) {
    Handle *h = (Handle *)hp;
    return (int)cudaMemcpy(links, h->links, sizeof(Q) * h->n_links, cudaMemcpyDeviceToHost);
}

// kind 0 = heat bath, 1 = over-relaxation. Classes are processed in order, as on the CPU.
int lg_cuda_sweep(void *hp, int kind, double beta, uint64_t seed, uint32_t sweep, uint32_t replica) {
    Handle *h = (Handle *)hp;
    for (int c = 0; c < h->n_classes; ++c) {
        int count = h->offsets[c + 1] - h->offsets[c];
        int threads = 128, blocks = (count + threads - 1) / threads;
        update_class<<<blocks, threads>>>(h->links, h->nb, h->class_links + h->offsets[c], h->plaquette_sign,
                                          count, h->d, kind, beta, seed, sweep, replica);
    }
    return (int)cudaDeviceSynchronize();
}

// Average of a0 over all plaquettes.
int lg_cuda_plaquette(void *hp, double *result) {
    Handle *h = (Handle *)hp;
    int n_sites = h->n_links / h->d;
    double *dev; cudaError_t e;
    if ((e = cudaMalloc(&dev, sizeof(double)))) return (int)e;
    cudaMemset(dev, 0, sizeof(double));
    plaquette_sum<<<(n_sites + 127) / 128, 128>>>(h->links, h->nb, n_sites, h->d, dev);
    double sum = 0.0;
    e = cudaMemcpy(&sum, dev, sizeof(double), cudaMemcpyDeviceToHost);
    cudaFree(dev);
    *result = sum / ((double)n_sites * h->d * (h->d - 1) / 2);
    return (int)e;
}

void lg_cuda_free(void *hp) {
    Handle *h = (Handle *)hp;
    if (!h) return;
    cudaFree(h->links); cudaFree(h->nb); cudaFree(h->class_links);
    if (h->plaquette_sign) cudaFree(h->plaquette_sign);
    free(h->offsets); free(h);
}

}  // extern "C"
