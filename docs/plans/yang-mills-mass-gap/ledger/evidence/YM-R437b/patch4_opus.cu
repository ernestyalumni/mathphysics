// YM-R437b independent dual reader (blinded Opus author): exact D^4 Tr C^4 = Tr((BM)^4) mod p for the
// compressed patch transfer in every center sector. Input comes from emit_patch4_opus.py.
//
// BUILD:  nvcc -std=c++17 -O2 -arch=sm_86 patch4_opus.cu -o "$BUILD/patch4_opus"
// PILOT:  python3 -B emit_patch4_opus.py pilot | "$BUILD/patch4_opus" > pilot.rows   (first prime; 24 rows)
// FULL:   python3 -B emit_patch4_opus.py full  | "$BUILD/patch4_opus" > full.rows    (14 primes; 224 rows)
// The input header alone selects pilot or full; there are no options. Choose the claimed GPU with
// CUDA_VISIBLE_DEVICES. stdout holds only rows
//   patch4 cube interacting SECTOR PROJECTION PRIME NUMERATOR
// ordered by sector, then projection in input order (pilot: empty even fit; full: even fit), then prime.
// Diagnostics (timings, allocation, host second-trace residues) go to stderr.
//
// Dual algorithm. F is the unnormalized Walsh matrix, F^2 = N I, N = 2^14, and chart bit 13 is w.
// The input gives mhat = F m and, per channel, K_0 = Uhat + Vhat and K_1 = Uhat - Vhat, where
// B = diag(U) + diag(V) S_w. Then F B F / N = K / N with K(k,l) = K_{k_13}(k^l), and F M F / N = diag(mhat):
//   Tr((BM)^4) = N^-4 sum_e sum_k mhat(k) mhat(k^e) G(k,k^e)^2,   G = K diag(mhat) K,
//   G(k,k^e) = (g * mhat)(k),   g(u) = K_{k_13}(u) K_{(k^e)_13}(u^e)   (* = XOR convolution).
// One block handles difference e in two passes a = k_13 in {0,1}:
//   H = F(F g . F mhat) = N (g * mhat), accumulating mhat(k) mhat(k^e) H(k)^2 over rows with k_13 = a.
// The sum over e is N^2 N^4 Tr((BM)^4), so NUMERATOR = R * N^-6 mod p, as in the R435 dual reader.
// The empty projection has K_0 = K_1 = dhat0, which is the R435 dual P0 channel exactly (control).
// Overflow: every p < 2^31, so a + b < 2^32 in uint32 and products are < 2^62 in uint64. A thread adds
// 16 residues (< 2^35) and a block adds 1024 of those (< 2^45). The host adds 2^14 residues (< 2^45).
// All arithmetic is exact integer arithmetic, so results do not depend on the order of reduction.
#include <cuda_runtime.h>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
  std::fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); std::exit(2); } } while (0)

namespace {
constexpr uint32_t LOGN = 14, N = 1u << LOGN, HALF = N >> 1, WBIT = LOGN - 1;
constexpr uint32_t NSECTOR = 8, NPRIME = 14, BOUND_BITS = 397;
constexpr std::array<uint32_t, NPRIME> PRIMES{998244353u, 1004535809u, 469762049u, 167772161u,
    754974721u, 1224736769u, 2013265921u, 1811939329u, 2113929217u, 1000000007u,
    1000000009u, 1000000033u, 1000000087u, 1000000093u};
constexpr const char* PROJ_NAME[3] = {"empty", "even", "fit"};
constexpr uint32_t EMPTY = 0;
constexpr int THREADS = 1024;
constexpr size_t SHARED_BYTES = size_t(N) * 4;
constexpr size_t GPU_LIMIT = size_t(768) << 20;
constexpr size_t INPUT_BYTE_CAP = size_t(64) << 20;
static_assert(LOGN == 4 + 4 + 4 + 2, "WHT pass schedule assumes N = 2^14");
static_assert(HALF % THREADS == 0, "each thread must own the same number of half-rows");

[[noreturn]] void fail(const char* msg) { std::fprintf(stderr, "input error: %s\n", msg); std::exit(1); }

__host__ __device__ inline uint32_t addm(uint32_t a, uint32_t b, uint32_t p) { uint32_t s = a + b; return s >= p ? s - p : s; }
__host__ __device__ inline uint32_t subm(uint32_t a, uint32_t b, uint32_t p) { return a >= b ? a - b : a + p - b; }
__host__ __device__ inline uint32_t mulm(uint32_t a, uint32_t b, uint32_t p) { return uint32_t(uint64_t(a) * b % p); }

uint32_t powm(uint32_t b, uint64_t e, uint32_t p) {
  uint32_t r = 1 % p;
  for (; e; e >>= 1, b = mulm(b, b, p)) if (e & 1) r = mulm(r, b, p);
  return r;
}

bool isPrime(uint32_t n) {
  if (n < 2 || n % 2 == 0) return n == 2;
  for (uint32_t f = 3; uint64_t(f) * f <= n; f += 2) if (n % f == 0) return false;
  return true;
}

// Primality, distinctness, p < 2^31 and product > 2^397 for the registered list.
void checkPrimes() {
  std::vector<uint32_t> limb{1};
  for (uint32_t i = 0; i < NPRIME; ++i) {
    const uint32_t p = PRIMES[i];
    if (p >= (1u << 31) || !isPrime(p)) fail("registered modulus is not a prime below 2^31");
    for (uint32_t j = 0; j < i; ++j) if (PRIMES[j] == p) fail("registered primes repeat");
    uint64_t carry = 0;
    for (auto& x : limb) { const uint64_t t = uint64_t(x) * p + carry; x = uint32_t(t); carry = t >> 32; }
    if (carry) limb.push_back(uint32_t(carry));
  }
  uint32_t bits = 32 * uint32_t(limb.size() - 1);
  for (uint32_t top = limb.back(); top; top >>= 1) ++bits;
  if (bits <= BOUND_BITS) fail("prime product does not exceed 2^397");
}

// One radix-2^B pass over bits [lowBits, lowBits+B) of a shared array of length N, in registers.
template <int B>
__device__ void whtPass(uint32_t* s, int lowBits, uint32_t p) {
  constexpr int R = 1 << B;
  const uint32_t lowMask = (1u << lowBits) - 1;
  for (uint32_t g = threadIdx.x; g < (N >> B); g += blockDim.x) {
    const uint32_t base = (g & lowMask) | ((g >> lowBits) << (lowBits + B));
    uint32_t v[R];
#pragma unroll
    for (int r = 0; r < R; ++r) v[r] = s[base | (uint32_t(r) << lowBits)];
#pragma unroll
    for (int h = 1; h < R; h <<= 1)
#pragma unroll
      for (int i = 0; i < R; ++i)
        if (!(i & h)) { uint32_t a = v[i], b = v[i | h]; v[i] = addm(a, b, p); v[i | h] = subm(a, b, p); }
#pragma unroll
    for (int r = 0; r < R; ++r) s[base | (uint32_t(r) << lowBits)] = v[r];
  }
}

// Unnormalized in-place Walsh transform mod p (streamed 16384-element butterflies). The caller syncs
// before calling; the function syncs on exit.
__device__ void wht(uint32_t* s, uint32_t p) {
  whtPass<4>(s, 10, p); __syncthreads();
  whtPass<4>(s, 6, p);  __syncthreads();
  whtPass<4>(s, 2, p);  __syncthreads();
  whtPass<2>(s, 0, p);  __syncthreads();
}

// Grid x = spectral difference e. One launch per channel (k0 = K_0, k1 = K_1 = k0 + N).
// partial[e] = sum_k mhat(k) mhat(k^e) H(k)^2 mod p, where H(k) = N G(k, k^e).
__global__ void __launch_bounds__(THREADS) bandKernel(const uint32_t* __restrict__ mh,
    const uint32_t* __restrict__ fmh, const uint32_t* __restrict__ k0, uint32_t p,
    uint64_t* __restrict__ partial) {
  extern __shared__ uint32_t s[];
  __shared__ uint64_t warpSum[THREADS / 32];
  const uint32_t e = blockIdx.x, eTop = e >> WBIT;
  const uint32_t* k1 = k0 + N;

  uint64_t acc = 0;                                    // 2 * HALF / THREADS = 16 terms < 2^31
  for (uint32_t a = 0; a < 2; ++a) {                   // a = bit 13 of the row index k
    const uint32_t* left = a ? k1 : k0;                // K_{k_13}
    const uint32_t* right = (a ^ eTop) ? k1 : k0;      // K_{(k^e)_13}
    for (uint32_t u = threadIdx.x; u < N; u += blockDim.x) s[u] = mulm(left[u], right[u ^ e], p);  // g
    __syncthreads();
    wht(s, p);                                                                                      // F g
    for (uint32_t i = threadIdx.x; i < N; i += blockDim.x) s[i] = mulm(s[i], fmh[i], p);           // . F mhat
    __syncthreads();
    wht(s, p);                                                                                      // N (g * mhat)
    for (uint32_t i = threadIdx.x; i < HALF; i += blockDim.x) {
      const uint32_t k = (a << WBIT) | i, h = s[k];
      acc += mulm(mulm(mh[k], mh[k ^ e], p), mulm(h, h, p), p);
    }
    __syncthreads();                                   // s is refilled by the next pass
  }
  for (int o = 16; o > 0; o >>= 1) acc += __shfl_down_sync(0xffffffffu, acc, o);
  if ((threadIdx.x & 31) == 0) warpSum[threadIdx.x >> 5] = acc;
  __syncthreads();
  if (threadIdx.x < 32) {
    uint64_t v = threadIdx.x < blockDim.x / 32 ? warpSum[threadIdx.x] : 0;
    for (int o = 16; o > 0; o >>= 1) v += __shfl_down_sync(0xffffffffu, v, o);
    if (threadIdx.x == 0) partial[e] = v % p;
  }
}

void hostWht(std::vector<uint32_t>& a, uint32_t p) {
  for (uint32_t h = 1; h < N; h <<= 1)
    for (uint32_t i = 0; i < N; i += 2 * h)
      for (uint32_t j = i; j < i + h; ++j) {
        const uint32_t x = a[j], y = a[j + h];
        a[j] = addm(x, y, p); a[j + h] = subm(x, y, p);
      }
}

// Host diagnostic: Tr((BM)^2) = N^-3 sum_k mhat(k) [F(F K_{k_13}^2 . F mhat)](k) mod p.
uint32_t hostSecond(const uint32_t* k0, const std::vector<uint32_t>& mh, const std::vector<uint32_t>& fmh, uint32_t p) {
  std::vector<uint32_t> t(N);
  uint64_t total = 0;                                  // 2^14 residues: < 2^45
  for (uint32_t a = 0; a < 2; ++a) {
    const uint32_t* k = k0 + a * N;
    for (uint32_t i = 0; i < N; ++i) t[i] = mulm(k[i], k[i], p);
    hostWht(t, p);
    for (uint32_t i = 0; i < N; ++i) t[i] = mulm(t[i], fmh[i], p);
    hostWht(t, p);
    for (uint32_t i = 0; i < HALF; ++i) { const uint32_t r = (a << WBIT) | i; total += mulm(mh[r], t[r], p); }
  }
  return mulm(uint32_t(total % p), powm(powm(N % p, p - 2, p), 3, p), p);
}

std::vector<unsigned char> readAll() {
  std::vector<unsigned char> bytes;
  static unsigned char buf[1 << 16];
  size_t got;
  while ((got = std::fread(buf, 1, sizeof buf, stdin)) > 0) {
    bytes.insert(bytes.end(), buf, buf + got);
    if (bytes.size() > INPUT_BYTE_CAP) fail("input exceeds 64 MiB, larger than the full run");
  }
  if (std::ferror(stdin)) fail("read error on stdin");
  return bytes;
}
}  // namespace

int main() {
  // ---- read and validate the whole input before touching the GPU
  const std::vector<unsigned char> bytes = readAll();
  if (bytes.size() % 4 != 0 || bytes.size() < 16) fail("input is not a whole number of 32-bit words");
  std::vector<uint32_t> w(bytes.size() / 4);
  for (size_t i = 0; i < w.size(); ++i)
    w[i] = uint32_t(bytes[4 * i]) | uint32_t(bytes[4 * i + 1]) << 8 | uint32_t(bytes[4 * i + 2]) << 16 | uint32_t(bytes[4 * i + 3]) << 24;
  if (w[0] != N || w[2] != NSECTOR) fail("header must be (16384, NPRIME, 8, NPROJ, codes...)");
  const uint32_t nprime = w[1], nproj = w[3];
  if (nproj == 0 || nproj > 3 || w.size() < 4 + size_t(nproj)) fail("bad projection count");
  const std::vector<uint32_t> proj(w.begin() + 4, w.begin() + 4 + nproj);
  const bool pilot = nprime == 1 && proj == std::vector<uint32_t>{0, 1, 2};
  const bool full = nprime == NPRIME && proj == std::vector<uint32_t>{1, 2};
  if (!pilot && !full) fail("header is neither pilot (1 prime; empty even fit) nor full (14 primes; even fit)");
  checkPrimes();

  const uint32_t nchan = NSECTOR * nproj;              // channel c = sector * nproj + projection index
  const size_t head = 4 + nproj, perPrime = 1 + size_t(N) + size_t(nchan) * 2 * N;
  if (w.size() != head + nprime * perPrime) fail("input length does not match the header");
  for (uint32_t q = 0; q < nprime; ++q) {
    const size_t off = head + q * perPrime;
    const uint32_t p = w[off];
    if (p != PRIMES[q]) fail("prime order differs from the registered order");
    for (size_t i = 1; i < perPrime; ++i) if (w[off + i] >= p) fail("residue not reduced modulo its prime");
    for (uint32_t i = 0; i < N; ++i) if (w[off + 1 + i] == 0) fail("mhat residue is zero (mhat is a power of two)");
    for (uint32_t c = 0; c < nchan; ++c) {
      const uint32_t* k0 = w.data() + off + 1 + N + size_t(c) * 2 * N;
      const uint32_t* k1 = k0 + N;
      for (uint32_t i = HALF; i < N; ++i) if (k0[i] != k1[i]) fail("K_0 != K_1 at t_13 = 1 (Vhat not supported on bit 13 = 0)");
      if (proj[c % nproj] == EMPTY)
        for (uint32_t i = 0; i < HALF; ++i) if (k0[i] != k1[i]) fail("empty projection carries V != 0");
    }
  }
  std::fprintf(stderr, "run %s: %u prime(s), %u channels\n", pilot ? "pilot" : "full", nprime, nchan);

  // ---- device setup
  int dev = 0, optin = 0;
  CK(cudaGetDevice(&dev));
  CK(cudaDeviceGetAttribute(&optin, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev));
  if (size_t(optin) < SHARED_BYTES + sizeof(uint64_t) * (THREADS / 32)) fail("device lacks 64 KiB opt-in shared memory per block");
  const size_t bytesM = size_t(N) * 4, bytesK = size_t(nchan) * 2 * N * 4, bytesP = size_t(nchan) * N * 8;
  const size_t devBytes = 2 * bytesM + bytesK + bytesP;
  if (devBytes >= GPU_LIMIT) fail("device allocation would exceed 768 MiB");
  uint32_t *dM, *dFM, *dK; uint64_t* dP;
  CK(cudaMalloc(&dM, bytesM)); CK(cudaMalloc(&dFM, bytesM)); CK(cudaMalloc(&dK, bytesK)); CK(cudaMalloc(&dP, bytesP));
  CK(cudaFuncSetAttribute(bandKernel, cudaFuncAttributeMaxDynamicSharedMemorySize, int(SHARED_BYTES)));
  size_t freeB = 0, totalB = 0;
  CK(cudaMemGetInfo(&freeB, &totalB));
  std::fprintf(stderr, "device allocation %.2f MiB; device in use (all processes) %.1f of %.1f MiB\n",
               devBytes / 1048576.0, (totalB - freeB) / 1048576.0, totalB / 1048576.0);

  // ---- one prime at a time; result[c * nprime + q]
  std::vector<uint32_t> result(size_t(nchan) * nprime);
  std::vector<uint64_t> partial(size_t(nchan) * N);
  const auto t0 = std::chrono::steady_clock::now();
  for (uint32_t q = 0; q < nprime; ++q) {
    const auto tq = std::chrono::steady_clock::now();
    const uint32_t p = PRIMES[q];
    const uint32_t* base = w.data() + head + q * perPrime + 1;  // mhat, then channels (K_0, K_1)
    const std::vector<uint32_t> mh(base, base + N);
    std::vector<uint32_t> fmh = mh;
    hostWht(fmh, p);                                             // F mhat = N m mod p
    for (uint32_t c = 0; c < nchan; ++c)
      std::fprintf(stderr, "# second %u %s %u %u\n", c / nproj, PROJ_NAME[proj[c % nproj]], p,
                   hostSecond(base + N + size_t(c) * 2 * N, mh, fmh, p));
    CK(cudaMemcpy(dM, mh.data(), bytesM, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(dFM, fmh.data(), bytesM, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(dK, base + N, bytesK, cudaMemcpyHostToDevice));
    for (uint32_t c = 0; c < nchan; ++c) {                       // short launches: no display watchdog
      bandKernel<<<N, THREADS, SHARED_BYTES>>>(dM, dFM, dK + size_t(c) * 2 * N, p, dP + size_t(c) * N);
      CK(cudaGetLastError());
    }
    CK(cudaMemcpy(partial.data(), dP, bytesP, cudaMemcpyDeviceToHost));
    const uint32_t invN6 = powm(powm(N % p, p - 2, p), 6, p);   // N^-4 (dual) * N^-2 (two convolutions)
    for (uint32_t c = 0; c < nchan; ++c) {
      uint64_t sum = 0;                                          // 2^14 residues < 2^31: < 2^45
      for (uint32_t e = 0; e < N; ++e) sum += partial[size_t(c) * N + e];
      result[size_t(c) * nprime + q] = mulm(uint32_t(sum % p), invN6, p);
    }
    std::fprintf(stderr, "prime %u done in %.3f s\n", p,
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - tq).count());
  }
  std::fprintf(stderr, "total %.3f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  CK(cudaFree(dM)); CK(cudaFree(dFM)); CK(cudaFree(dK)); CK(cudaFree(dP));

  // ---- rows: sector, then projection (input order), then prime. Pilot 24 lines, full 224 lines.
  for (uint32_t c = 0; c < nchan; ++c)
    for (uint32_t q = 0; q < nprime; ++q)
      std::printf("patch4 cube interacting %u %s %u %u\n", c / nproj, PROJ_NAME[proj[c % nproj]], PRIMES[q],
                  result[size_t(c) * nprime + q]);
  return 0;
}
