// YM-N41D1: exact modular tensor contraction primitives.
// Draft, not compiled or executed. Gaussian integer pairs carry i^2=-1
// without choosing a square root modulo each prime.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace n41 {
using U32 = std::uint32_t;
using U64 = std::uint64_t;
using Size = std::size_t;

struct Residue {
    U32 re;
    U32 im;
};
static_assert(sizeof(Residue) == 2 * sizeof(U32), "interchange layout");

constexpr unsigned Tile = 16;
constexpr unsigned AxisThreads = 256;
constexpr unsigned MaxGrid = 65535;
constexpr unsigned TransposeA = 1;
constexpr unsigned TransposeB = 2;
constexpr unsigned ConjugateA = 4;
constexpr unsigned ConjugateB = 8;

void check(cudaError_t status, int line) {
    if (status != cudaSuccess) {
        std::fprintf(stderr, "CUDA status %d at source line %d\n",
                     int(status), line);
        throw std::runtime_error("device operation failed");
    }
}
#define N41_CUDA(expr) check((expr), __LINE__)

struct InvalidInput : std::runtime_error {
    using std::runtime_error::runtime_error;
};

Size multiplied(Size a, Size b) {
    if (a != 0 && b > std::numeric_limits<Size>::max() / a)
        throw InvalidInput("array length overflow");
    return a * b;
}

Size added(Size a, Size b) {
    if (b > std::numeric_limits<Size>::max() - a)
        throw InvalidInput("byte length overflow");
    return a + b;
}

bool prime_31(U32 p) {
    if (p < 3 || p >= (U32(1) << 31) || p % 2 == 0)
        return false;
    for (U32 divisor = 3; U64(divisor) * divisor <= p; divisor += 2)
        if (p % divisor == 0) return false;
    return true;
}

void validate_residues(const Residue *input, Size count, U32 p) {
    if (count != 0 && input == nullptr)
        throw InvalidInput("missing input");
    for (Size i = 0; i < count; ++i)
        if (input[i].re >= p || input[i].im >= p)
            throw InvalidInput("noncanonical residue");
}

template<class T> struct Device {
    T *data = nullptr;
    Size length = 0;
    explicit Device(Size n) : length(n) {
        if (n != 0)
            N41_CUDA(cudaMalloc(reinterpret_cast<void **>(&data),
                               multiplied(n, sizeof(T))));
    }
    Device(const Device &) = delete;
    Device &operator=(const Device &) = delete;
    ~Device() { if (data != nullptr) cudaFree(data); }

    void push(const T *source) {
        if (length != 0)
            N41_CUDA(cudaMemcpy(data, source, multiplied(length, sizeof(T)),
                               cudaMemcpyHostToDevice));
    }
    void pull(T *target) const {
        if (length != 0)
            N41_CUDA(cudaMemcpy(target, data, multiplied(length, sizeof(T)),
                               cudaMemcpyDeviceToHost));
    }
};

// All inputs are canonical in [0,p), with p < 2^31.
// Their sum fits U32 and their product fits U64.
__device__ inline U32 addmod(U32 a, U32 b, U32 p) {
    U32 sum = a + b;
    return sum >= p ? sum - p : sum;
}
__device__ inline U32 submod(U32 a, U32 b, U32 p) {
    return a >= b ? a - b : a + (p - b);
}
__device__ inline U32 mulmod(U32 a, U32 b, U32 p) {
    return U32((U64(a) * U64(b)) % U64(p));
}

__device__ inline Residue add(Residue a, Residue b, U32 p) {
    return {addmod(a.re, b.re, p), addmod(a.im, b.im, p)};
}
__device__ inline Residue multiply(Residue a, Residue b, U32 p) {
    U32 re = submod(mulmod(a.re, b.re, p), mulmod(a.im, b.im, p), p);
    U32 im = addmod(mulmod(a.re, b.im, p), mulmod(a.im, b.re, p), p);
    return {re, im};
}
__device__ inline Residue conjugate(Residue a, U32 p) {
    return {a.re, a.im == 0 ? 0u : p - a.im};
}

// Row-major product C = op(A) op(B). Every output belongs to one thread;
// the reduction order is fixed. Padding entries are exact modular zeros.
__global__ void matrix_product(const Residue *a, const Residue *b,
                               Residue *c, Size m, Size n, Size k,
                               U32 p, unsigned flags) {
    __shared__ Residue left[Tile][Tile];
    __shared__ Residue right[Tile][Tile];
    const unsigned tx = threadIdx.x;
    const unsigned ty = threadIdx.y;
    const Size row = Size(blockIdx.y) * Tile + ty;
    const Size col = Size(blockIdx.x) * Tile + tx;
    Residue sum{0, 0};

    for (Size base = 0; base < k; base += Tile) {
        const Size left_col = base + tx;
        const Size right_row = base + ty;
        Residue av{0, 0};
        Residue bv{0, 0};
        if (row < m && left_col < k) {
            av = flags & TransposeA ? a[left_col * m + row]
                                   : a[row * k + left_col];
            if (flags & ConjugateA) av = conjugate(av, p);
        }
        if (right_row < k && col < n) {
            bv = flags & TransposeB ? b[col * k + right_row]
                                   : b[right_row * n + col];
            if (flags & ConjugateB) bv = conjugate(bv, p);
        }
        left[ty][tx] = av;
        right[ty][tx] = bv;
        __syncthreads();
        for (unsigned offset = 0; offset < Tile; ++offset)
            sum = add(sum, multiply(left[ty][offset],
                                    right[offset][tx], p), p);
        __syncthreads();
    }
    if (row < m && col < n) c[row * n + col] = sum;
}

// Apply a CSR fusion/conversion map to one tensor axis. Layout:
//   input[outer,source_axis,inner], output[outer,target_axis,inner].
// Each thread owns one output; no scatter race or floating-point reduction.
__global__ void csr_axis(const U64 *row_ptr, const U32 *column,
                         const Residue *value, const Residue *input,
                         Residue *output, Size outer, Size source_axis,
                         Size target_axis, Size inner, U32 p) {
    const Size total = outer * target_axis * inner;
    const Size stride = Size(gridDim.x) * blockDim.x;
    for (Size index = Size(blockIdx.x) * blockDim.x + threadIdx.x;
         index < total; index += stride) {
        const Size lane = index % inner;
        const Size target = (index / inner) % target_axis;
        const Size batch = index / inner / target_axis;
        Residue sum{0, 0};
        for (U64 entry = row_ptr[target]; entry < row_ptr[target + 1]; ++entry) {
            const Size source = column[entry];
            const Size input_index = (batch * source_axis + source) * inner + lane;
            sum = add(sum, multiply(value[entry], input[input_index], p), p);
        }
        output[index] = sum;
    }
}

Size block_count(Size n, Size tile) {
    return n / tile + (n % tile != 0);
}

// The host ABI below is a small bounded validation interface. Production
// should retain the same device-side kernels with resident tensor tiles;
// it must not shuttle every local tensor through the host ABI.
extern "C" int n41_mod_gemm(U32 p, Size m, Size n, Size k,
                            unsigned flags, const Residue *a,
                            const Residue *b, Residue *out,
                            Size device_byte_cap) try {
    if (!prime_31(p) || m == 0 || n == 0 || k == 0 || flags > 15 ||
        out == nullptr || device_byte_cap == 0)
        throw InvalidInput("invalid GEMM arguments");
    Size na = multiplied(m, k);
    Size nb = multiplied(k, n);
    Size nc = multiplied(m, n);
    Size bytes = multiplied(added(added(na, nb), nc), sizeof(Residue));
    Size gx = block_count(n, Tile);
    Size gy = block_count(m, Tile);
    if (bytes > device_byte_cap || gx > MaxGrid || gy > MaxGrid)
        throw InvalidInput("GEMM footprint/grid exceeds supplied cap");
    validate_residues(a, na, p);
    validate_residues(b, nb, p);
    Device<Residue> da(na), db(nb), dc(nc);
    da.push(a);
    db.push(b);
    matrix_product<<<dim3(unsigned(gx), unsigned(gy)), dim3(Tile, Tile)>>>(
        da.data, db.data, dc.data, m, n, k, p, flags);
    N41_CUDA(cudaGetLastError());
    dc.pull(out);
    return 0;
} catch (const InvalidInput &) {
    return 2;
} catch (...) {
    return 1;
}

extern "C" int n41_mod_csr_axis(U32 p, Size outer, Size source_axis,
                                Size target_axis, Size inner, Size nnz,
                                const U64 *row_ptr, const U32 *column,
                                const Residue *value, const Residue *input,
                                Residue *out, Size device_byte_cap) try {
    if (!prime_31(p) || outer == 0 || source_axis == 0 ||
        target_axis == 0 || inner == 0 || row_ptr == nullptr ||
        (nnz != 0 && column == nullptr) || out == nullptr ||
        source_axis > std::numeric_limits<U32>::max() ||
        device_byte_cap == 0)
        throw InvalidInput("invalid CSR arguments");
    Size nin = multiplied(multiplied(outer, source_axis), inner);
    Size nout = multiplied(multiplied(outer, target_axis), inner);
    Size rows = added(target_axis, 1);
    Size bytes = multiplied(added(added(nin, nout), nnz), sizeof(Residue));
    bytes = added(bytes, multiplied(rows, sizeof(U64)));
    bytes = added(bytes, multiplied(nnz, sizeof(U32)));
    if (bytes > device_byte_cap)
        throw InvalidInput("CSR footprint exceeds supplied cap");
    if (row_ptr[0] != 0 || row_ptr[target_axis] != nnz)
        throw InvalidInput("invalid CSR endpoints");
    for (Size row = 0; row < target_axis; ++row)
        if (row_ptr[row] > row_ptr[row + 1] || row_ptr[row + 1] > nnz)
            throw InvalidInput("invalid CSR row interval");
    for (Size entry = 0; entry < nnz; ++entry)
        if (column[entry] >= source_axis)
            throw InvalidInput("CSR column out of range");
    validate_residues(input, nin, p);
    validate_residues(value, nnz, p);
    Device<U64> drow(rows);
    Device<U32> dcol(nnz);
    Device<Residue> dval(nnz), din(nin), dout(nout);
    drow.push(row_ptr);
    dcol.push(column);
    dval.push(value);
    din.push(input);
    unsigned blocks = unsigned(std::min(Size(MaxGrid),
                                       block_count(nout, AxisThreads)));
    csr_axis<<<blocks, AxisThreads>>>(drow.data, dcol.data, dval.data,
                                    din.data, dout.data, outer, source_axis,
                                    target_axis, inner, p);
    N41_CUDA(cudaGetLastError());
    dout.pull(out);
    return 0;
} catch (const InvalidInput &) {
    return 2;
} catch (...) {
    return 1;
}

} // namespace n41
