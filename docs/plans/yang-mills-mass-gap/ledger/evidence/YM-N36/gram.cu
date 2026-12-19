// Exact modular SU(2) degree-one positive-factor Gram contraction.
// Registered N36 control. Coordinates and loop characters are integer-scaled.
#include <cuda_runtime.h>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

constexpr int POINTS = 24;
constexpr int TRIPLES = POINTS * POINTS * POINTS;
constexpr int FEATURES = 8;
constexpr int THREADS = 256;
constexpr int BETAS = 5;
constexpr int PRIMES = 4;

struct Coupling {
    int numerator;
    int denominator;
    const char* label;
};

constexpr std::array<Coupling, BETAS> couplings{{
    {0, 1, "0"}, {1, 10, "1/10"}, {1, 2, "1/2"},
    {1, 1, "1"}, {11949, 5000, "11949/5000"}
}};
constexpr std::array<uint32_t, PRIMES> primes{{
    2147483647u, 2147483629u, 2147483587u, 2147483579u
}};

struct Quaternion {
    int a, b, c, d;
};

__device__ Quaternion point(int index) {
    if (index < 8) {
        int v[4] = {0, 0, 0, 0};
        v[index / 2] = (index % 2 == 0) ? 2 : -2;
        return {v[0], v[1], v[2], v[3]};
    }
    int mask = index - 8;
    return {mask & 1 ? 1 : -1, mask & 2 ? 1 : -1,
            mask & 4 ? 1 : -1, mask & 8 ? 1 : -1};
}

__device__ Quaternion conjugate(Quaternion q) {
    return {q.a, -q.b, -q.c, -q.d};
}

__device__ Quaternion multiply(Quaternion p, Quaternion q) {
    return {
        p.a*q.a - p.b*q.b - p.c*q.c - p.d*q.d,
        p.a*q.b + p.b*q.a + p.c*q.d - p.d*q.c,
        p.a*q.c - p.b*q.d + p.c*q.a + p.d*q.b,
        p.a*q.d + p.b*q.c - p.c*q.b + p.d*q.a
    };
}

__device__ void features(Quaternion q1, Quaternion q2, Quaternion q3, int* out) {
    Quaternion c1 = conjugate(q1);
    Quaternion c2 = conjugate(q2);
    Quaternion c3 = conjugate(q3);
    Quaternion pair13 = multiply(c1, c3);
    out[0] = 4;
    out[1] = 4*q1.a;
    out[2] = 4*q2.a;
    out[3] = 2*multiply(q1, c2).a;
    out[4] = 4*q3.a;
    out[5] = 2*pair13.a;
    out[6] = 2*multiply(c2, q3).a;
    out[7] = multiply(pair13, q2).a;
}

__device__ uint32_t mul_mod(uint32_t a, uint32_t b, uint32_t p) {
    return static_cast<uint32_t>((static_cast<uint64_t>(a)*b) % p);
}

__device__ uint32_t add_mod(uint32_t a, uint32_t b, uint32_t p) {
    // Every registered modulus is below 2^31.
    uint32_t sum = a + b;
    return sum >= p ? sum - p : sum;
}

__device__ uint32_t weight(int n, int d, int real, uint32_t p) {
    uint64_t base = static_cast<uint64_t>(4*d + 2*n + n*real);
    return static_cast<uint32_t>((base*base) % p);
}

// One block per ordered feature pair, coupling, and modulus.
__global__ void gram(const int* numerators, const int* denominators,
                     const uint32_t* moduli, uint32_t* output) {
    int id = blockIdx.x;
    int j = id % FEATURES;
    id /= FEATURES;
    int i = id % FEATURES;
    id /= FEATURES;
    int mod_index = id % PRIMES;
    int beta_index = id / PRIMES;
    uint32_t p = moduli[mod_index];
    int n = numerators[beta_index];
    int d = denominators[beta_index];
    uint32_t sum = 0;

    for (int k = threadIdx.x; k < TRIPLES; k += blockDim.x) {
        Quaternion q1 = point(k / (POINTS*POINTS));
        Quaternion q2 = point((k / POINTS) % POINTS);
        Quaternion q3 = point(k % POINTS);
        int f[FEATURES];
        features(q1, q2, q3, f);
        int signed_factor = f[i]*f[j];
        uint32_t mag = static_cast<uint32_t>(signed_factor < 0 ? -signed_factor : signed_factor);
        uint32_t term = mul_mod(weight(n,d,q1.a,p), weight(n,d,q2.a,p), p);
        term = mul_mod(term, weight(n,d,q3.a,p), p);
        term = mul_mod(term, mag, p);
        if (signed_factor < 0 && term != 0) {
            term = p - term;
        }
        sum = add_mod(sum, term, p);
    }

    __shared__ uint32_t sums[THREADS];
    sums[threadIdx.x] = sum;
    __syncthreads();
    for (int stride = THREADS/2; stride > 0; stride /= 2) {
        if (threadIdx.x < stride) {
            sums[threadIdx.x] = add_mod(sums[threadIdx.x], sums[threadIdx.x+stride], p);
        }
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        output[blockIdx.x] = sums[0];
    }
}

void check(cudaError_t status, const char* operation) {
    if (status != cudaSuccess) {
        std::fprintf(stderr, "%s: %s\n", operation, cudaGetErrorString(status));
        std::exit(1);
    }
}

int main() {
    std::array<int, BETAS> n{}, d{};
    for (int b=0; b<BETAS; ++b) {
        n[b] = couplings[b].numerator;
        d[b] = couplings[b].denominator;
    }
    int* dn = nullptr;
    int* dd = nullptr;
    uint32_t* dp = nullptr;
    uint32_t* output = nullptr;
    constexpr int records = BETAS*PRIMES*FEATURES*FEATURES;
    check(cudaMalloc(&dn, sizeof(n)), "allocate numerators");
    check(cudaMalloc(&dd, sizeof(d)), "allocate denominators");
    check(cudaMalloc(&dp, sizeof(primes)), "allocate primes");
    check(cudaMalloc(&output, records*sizeof(uint32_t)), "allocate results");
    check(cudaMemcpy(dn,n.data(),sizeof(n),cudaMemcpyHostToDevice), "copy numerators");
    check(cudaMemcpy(dd,d.data(),sizeof(d),cudaMemcpyHostToDevice), "copy denominators");
    check(cudaMemcpy(dp,primes.data(),sizeof(primes),cudaMemcpyHostToDevice), "copy primes");

    gram<<<records,THREADS>>>(dn,dd,dp,output);
    check(cudaGetLastError(), "launch Gram contraction");
    check(cudaDeviceSynchronize(), "finish Gram contraction");
    std::vector<uint32_t> host(records);
    check(cudaMemcpy(host.data(),output,records*sizeof(uint32_t),cudaMemcpyDeviceToHost),
          "copy result");

    std::puts("beta,i,j,prime,residue");
    int k=0;
    for (int b=0; b<BETAS; ++b) {
        for (uint32_t prime : primes) {
            for (int i=0; i<FEATURES; ++i) {
                for (int j=0; j<FEATURES; ++j) {
                    std::printf("%s,%d,%d,%u,%u\n", couplings[b].label, i, j,
                                prime, host[k++]);
                }
            }
        }
    }
    check(cudaFree(output), "free results");
    check(cudaFree(dp), "free primes");
    check(cudaFree(dd), "free denominators");
    check(cudaFree(dn), "free numerators");
    return 0;
}
