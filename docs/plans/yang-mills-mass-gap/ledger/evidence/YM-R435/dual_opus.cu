// R435b independent dual reader: full fourth trace Z4 = Tr A^4 and retained Z4_P0, per sector and prime.
//
// Dual algorithm (design-p4.md). Here F is the unnormalized Walsh matrix, F^2 = N I, and N = 2^14.
// In dual coordinates A ~ D K / N, with D = diag(mh) (dual diagonal) and K_xy = k(x^y) (dual kernel).
//   Tr A^4 = N^-4 Tr (DK)^4.
//   B = K D K is symmetric, and B_{x,x^e} = (g_e * mh)(x), where g_e(u) = k(u) k(u^e) and * is XOR convolution.
//   Tr (DK)^4 = sum_e sum_x mh(x) mh(x^e) B_{x,x^e}^2.
// For each difference e, one CUDA block computes H_e = F( F g_e . F mh ) = N (g_e * mh)
// with no 1/N factor, then accumulates sum_x mh(x) mh(x^e) H_e(x)^2 = N^2 * (contribution of e).
// The result is Z4 = R * N^-6 mod p: N^-4 for the dual scaling and N^-2 for the two convolution inverses.
// Overflow bounds: every p < 2^31. Residues < p, so a+b < 2^32 and a+p-b < 2^32 fit in uint32.
// A product is < 2^62 in uint64. A thread adds at most 16 residues (< 2^35). A block adds 1024 of those (< 2^45).
// The host adds 2^14 residues (< 2^45). All of these fit in uint64.
#include <cuda_runtime.h>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <iterator>
#include <vector>

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
  std::fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); std::exit(2); } } while (0)

namespace {
constexpr uint32_t LOGN = 14, N = 1u << LOGN, NPRIME = 11, NSECTOR = 8, NCHAN = 2 * NSECTOR;
constexpr std::array<uint32_t, NPRIME> PRIMES{998244353u, 1004535809u, 469762049u, 167772161u,
    754974721u, 1224736769u, 2013265921u, 1811939329u, 2113929217u, 1000000007u, 1000000009u};
constexpr int THREADS = 1024;
constexpr size_t GPU_LIMIT = size_t(768) << 20;
static_assert(LOGN == 4 + 4 + 4 + 2, "WHT pass schedule assumes N = 2^14");

[[noreturn]] void fail(const char* msg) { std::fprintf(stderr, "input error: %s\n", msg); std::exit(1); }

__host__ __device__ inline uint32_t addm(uint32_t a, uint32_t b, uint32_t p) { uint32_t s = a + b; return s >= p ? s - p : s; }
__host__ __device__ inline uint32_t subm(uint32_t a, uint32_t b, uint32_t p) { return a >= b ? a - b : a + p - b; }
__host__ __device__ inline uint32_t mulm(uint32_t a, uint32_t b, uint32_t p) { return uint32_t(uint64_t(a) * b % p); }

uint32_t powm(uint32_t b, uint64_t e, uint32_t p) {
  uint32_t r = 1 % p;
  for (; e; e >>= 1, b = mulm(b, b, p)) if (e & 1) r = mulm(r, b, p);
  return r;
}

// One radix-2^B pass over bits [lowBits, lowBits+B) of a shared array of length N. It is done in registers.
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

// Unnormalized in-place Walsh transform mod p. The caller must sync before calling. The function syncs on exit.
__device__ void wht(uint32_t* s, uint32_t p) {
  whtPass<4>(s, 10, p); __syncthreads();
  whtPass<4>(s, 6, p);  __syncthreads();
  whtPass<4>(s, 2, p);  __syncthreads();
  whtPass<2>(s, 0, p);  __syncthreads();
}

// Grid: x = difference e, y = channel c = 2*sector + kind (0: dhat, 1: dhat0).
// partial[c*N+e] = sum_x mh(x) mh(x^e) H_e(x)^2 mod p.
__global__ void __launch_bounds__(THREADS) differenceKernel(const uint32_t* __restrict__ mh,
    const uint32_t* __restrict__ fmh, const uint32_t* __restrict__ kern, uint32_t p, uint64_t* __restrict__ partial) {
  extern __shared__ uint32_t s[];
  __shared__ uint64_t warpSum[THREADS / 32];
  const uint32_t e = blockIdx.x, c = blockIdx.y;
  const uint32_t* k = kern + size_t(c) * N;

  for (uint32_t i = threadIdx.x; i < N; i += blockDim.x) s[i] = mulm(k[i], k[i ^ e], p);   // g_e
  __syncthreads();
  wht(s, p);                                                                                // F g_e
  for (uint32_t i = threadIdx.x; i < N; i += blockDim.x) s[i] = mulm(s[i], fmh[i], p);    // . F mh
  __syncthreads();
  wht(s, p);                                                                                // H_e = N (g_e * mh)

  uint64_t acc = 0;  // <= 16 terms < 2^31 each
  for (uint32_t i = threadIdx.x; i < N; i += blockDim.x) {
    const uint32_t h = s[i];
    acc += mulm(mulm(mh[i], mh[i ^ e], p), mulm(h, h, p), p);
  }
  for (int o = 16; o > 0; o >>= 1) acc += __shfl_down_sync(0xffffffffu, acc, o);
  if ((threadIdx.x & 31) == 0) warpSum[threadIdx.x >> 5] = acc;
  __syncthreads();
  if (threadIdx.x < 32) {
    uint64_t v = threadIdx.x < blockDim.x / 32 ? warpSum[threadIdx.x] : 0;
    for (int o = 16; o > 0; o >>= 1) v += __shfl_down_sync(0xffffffffu, v, o);
    if (threadIdx.x == 0) partial[size_t(c) * N + e] = v % p;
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
}  // namespace

int main() {
  std::ios::sync_with_stdio(false);
  // Read stdin and validate it before any GPU allocation.
  const std::vector<unsigned char> bytes((std::istreambuf_iterator<char>(std::cin)), std::istreambuf_iterator<char>());
  const size_t perPrime = 1 + size_t(N) + size_t(NCHAN) * N;
  const size_t expectWords = 3 + NPRIME * perPrime;
  if (bytes.size() != 4 * expectWords) fail("input length does not match header (N,11,8) layout");
  std::vector<uint32_t> w(expectWords);
  for (size_t i = 0; i < expectWords; ++i)
    w[i] = uint32_t(bytes[4 * i]) | uint32_t(bytes[4 * i + 1]) << 8 | uint32_t(bytes[4 * i + 2]) << 16 | uint32_t(bytes[4 * i + 3]) << 24;
  if (w[0] != N || w[1] != NPRIME || w[2] != NSECTOR) fail("header must be (16384, 11, 8)");
  for (uint32_t q = 0; q < NPRIME; ++q) {
    const size_t off = 3 + q * perPrime;
    const uint32_t p = w[off];
    if (p != PRIMES[q]) fail("prime order differs from registered order");
    for (size_t i = 1; i < perPrime; ++i) if (w[off + i] >= p) fail("residue not reduced modulo its prime");
  }

  // Allocate on the device. The total is checked against the 768 MiB cap.
  const size_t bytesM = size_t(N) * 4, bytesK = size_t(NCHAN) * N * 4, bytesP = size_t(NCHAN) * N * 8;
  const size_t devBytes = 2 * bytesM + bytesK + bytesP;
  if (devBytes >= GPU_LIMIT) fail("device allocation would exceed 768 MiB");
  uint32_t *dM, *dFM, *dK; uint64_t* dP;
  CK(cudaMalloc(&dM, bytesM)); CK(cudaMalloc(&dFM, bytesM)); CK(cudaMalloc(&dK, bytesK)); CK(cudaMalloc(&dP, bytesP));
  CK(cudaFuncSetAttribute(differenceKernel, cudaFuncAttributeMaxDynamicSharedMemorySize, int(N * 4)));
  std::fprintf(stderr, "device allocation %.2f MiB\n", devBytes / 1048576.0);

  // result[sector][prime][kind]
  std::vector<std::array<uint32_t, 2>> result(NSECTOR * NPRIME);
  std::vector<uint64_t> partial(size_t(NCHAN) * N);
  const auto t0 = std::chrono::steady_clock::now();
  for (uint32_t q = 0; q < NPRIME; ++q) {
    const auto tq = std::chrono::steady_clock::now();
    const uint32_t p = PRIMES[q];
    const uint32_t* base = w.data() + 3 + q * perPrime + 1;  // mh, then channels in order (sector, kind)
    std::vector<uint32_t> mh(base, base + N), fmh = mh;
    hostWht(fmh, p);
    CK(cudaMemcpy(dM, mh.data(), bytesM, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(dFM, fmh.data(), bytesM, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(dK, base + N, bytesK, cudaMemcpyHostToDevice));
    differenceKernel<<<dim3(N, NCHAN), THREADS, N * 4>>>(dM, dFM, dK, p, dP);
    CK(cudaGetLastError());
    CK(cudaMemcpy(partial.data(), dP, bytesP, cudaMemcpyDeviceToHost));

    const uint32_t invN6 = powm(powm(N % p, p - 2, p), 6, p);  // N^-4 (dual) * N^-2 (two convolution inverses)
    for (uint32_t c = 0; c < NCHAN; ++c) {
      uint64_t sum = 0;  // 2^14 residues < 2^31: < 2^45
      for (uint32_t e = 0; e < N; ++e) sum += partial[size_t(c) * N + e];
      result[(c / 2) * NPRIME + q][c % 2] = mulm(uint32_t(sum % p), invN6, p);
    }
    std::fprintf(stderr, "prime %u done in %.3f s\n", p,
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - tq).count());
  }
  std::fprintf(stderr, "total %.3f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  CK(cudaFree(dM)); CK(cudaFree(dFM)); CK(cudaFree(dK)); CK(cudaFree(dP));

  // Canonical output: 88 lines, sector-major, prime-minor.
  for (uint32_t sct = 0; sct < NSECTOR; ++sct)
    for (uint32_t q = 0; q < NPRIME; ++q) {
      const auto& r = result[sct * NPRIME + q];
      std::printf("fourth cube interacting %u %u %u %u\n", sct, PRIMES[q], r[0], r[1]);
    }
  return 0;
}
