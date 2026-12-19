// N29 exact modular / FP64 CUDA slice contraction.
// Build: nvcc -O3 -std=c++17 -arch=sm_86 n29_slice.cu -o n29_slice_gpu
#include <cuda_runtime.h>
#include <algorithm>
#include "n29_slice.hpp"

namespace n29 {

constexpr int threads = 256;
constexpr int max_blocks = 4096;

inline void cuda_check(cudaError_t status, const char* operation) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}

#define N29_CUDA(operation) cuda_check((operation), #operation)

template <class T>
class DeviceBuffer {
    T* ptr_ = nullptr;
    std::size_t count_ = 0;

public:
    DeviceBuffer() = default;
    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;
    ~DeviceBuffer() {
        if (ptr_) cudaFree(ptr_);
    }

    void allocate(std::size_t count) {
        require(ptr_ == nullptr && count > 0, "invalid device allocation");
        count_ = count;
        N29_CUDA(cudaMalloc(reinterpret_cast<void**>(&ptr_), count * sizeof(T)));
    }

    void upload(const std::vector<T>& host) {
        allocate(host.size());
        N29_CUDA(cudaMemcpy(ptr_, host.data(), count_ * sizeof(T), cudaMemcpyHostToDevice));
    }

    std::vector<T> download() const {
        require(ptr_ != nullptr, "read of unallocated device buffer");
        std::vector<T> host(count_);
        N29_CUDA(cudaMemcpy(host.data(), ptr_, count_ * sizeof(T), cudaMemcpyDeviceToHost));
        return host;
    }

    T* data() { return ptr_; }
    const T* data() const { return ptr_; }
};

inline int blocks_for(std::size_t items) {
    return static_cast<int>(std::min<std::size_t>(
        max_blocks, (items + threads - 1) / threads));
}

template <class Ops>
__global__ void slice_kernel(
    PlaneLayout layout, const typename Ops::Value* factors,
    typename Ops::Value* matrix, Ops ops) {
    using T = typename Ops::Value;
    std::size_t total = static_cast<std::size_t>(layout.left_count) * layout.right_count;
    std::size_t start = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    std::size_t stride = static_cast<std::size_t>(gridDim.x) * blockDim.x;

    for (std::size_t pos = start; pos < total; pos += stride) {
        int l = static_cast<int>(pos / layout.right_count);
        int r = static_cast<int>(pos % layout.right_count);
        int left[vertices], right[vertices];
        decode_state(l, layout.left, left);
        decode_state(r, layout.right, right);
        T result = 0;

        // For each remaining pair (s3,s1), multiply the length-two
        // transfer across vertices 0,1 by the transfer across 2,3.
        // This is trace[(V0 V1)(V2 V3)], with no stored ring arrays.
        for (int s3 = 0; s3 < layout.yz[3]; ++s3) {
            for (int s1 = 0; s1 < layout.yz[1]; ++s1) {
                T p = 0, q = 0;
                for (int s0 = 0; s0 < layout.yz[0]; ++s0) {
                    T a = factors[vertex_offset(layout, 0, left[0], right[0], s3, s0)];
                    T b = factors[vertex_offset(layout, 1, left[1], right[1], s0, s1)];
                    p = ops.add(p, ops.mul(a, b));
                }
                for (int s2 = 0; s2 < layout.yz[2]; ++s2) {
                    T c = factors[vertex_offset(layout, 2, left[2], right[2], s1, s2)];
                    T d = factors[vertex_offset(layout, 3, left[3], right[3], s2, s3)];
                    q = ops.add(q, ops.mul(c, d));
                }
                result = ops.add(result, ops.mul(p, q));
            }
        }
        matrix[pos] = result;
    }
}

template <class Ops>
__global__ void weight_kernel(
    SlabLayout layout, const typename Ops::Value* weights,
    typename Ops::Value* products, Ops ops) {
    int start = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = gridDim.x * blockDim.x;
    for (int pos = start; pos < layout.count; pos += stride)
        products[pos] = slab_weight(layout, weights, pos, ops);
}

template <class Ops>
__global__ void join_kernel(
    int nx, int nleft, int nright,
    const typename Ops::Value* left_matrix,
    const typename Ops::Value* middle_matrix,
    const typename Ops::Value* right_matrix,
    const typename Ops::Value* left_weights,
    const typename Ops::Value* right_weights,
    typename Ops::Value* partials, Ops ops) {
    using T = typename Ops::Value;
    __shared__ T shared[threads];

    std::size_t total = static_cast<std::size_t>(nleft) * nright;
    std::size_t start = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    std::size_t stride = static_cast<std::size_t>(gridDim.x) * blockDim.x;
    T sum = 0;
    for (std::size_t pos = start; pos < total; pos += stride) {
        int l = static_cast<int>(pos / nright);
        int r = static_cast<int>(pos % nright);
        T term = ops.mul(left_matrix[l], left_weights[l]);
        term = ops.mul(term, middle_matrix[pos]);
        if (nx == 2) {
            term = ops.mul(term, right_weights[r]);
            term = ops.mul(term, right_matrix[r]);
        }
        sum = ops.add(sum, term);
    }
    shared[threadIdx.x] = sum;
    __syncthreads();

    for (int offset = threads / 2; offset != 0; offset /= 2) {
        if (threadIdx.x < offset)
            shared[threadIdx.x] = ops.add(shared[threadIdx.x], shared[threadIdx.x + offset]);
        __syncthreads();
    }
    if (threadIdx.x == 0) partials[blockIdx.x] = shared[0];
}

template <class Ops>
void solve_gpu(std::istream& input, Header header, Ops ops) {
    using T = typename Ops::Value;
    auto network = read_network<T>(input, header);
    int nleft = network.slabs[0].layout.count;
    int nright = header.nx == 2 ? network.slabs[1].layout.count : 1;
    int join_blocks = blocks_for(static_cast<std::size_t>(nleft) * nright);

    std::size_t elements = join_blocks;
    for (int p = 0; p <= header.nx; ++p) {
        const auto& plane = network.planes[p];
        elements += plane.factors.size() +
            static_cast<std::size_t>(plane.layout.left_count) * plane.layout.right_count;
    }
    for (int s = 0; s < header.nx; ++s)
        elements += network.slabs[s].weights.size() + network.slabs[s].layout.count;
    std::size_t planned = elements * sizeof(T);
    require(planned <= gpu_array_cap, "planned GPU arrays exceed the registered 500 MiB cap");

    std::size_t free_device = 0, total_device = 0;
    N29_CUDA(cudaMemGetInfo(&free_device, &total_device));
    require(planned <= free_device, "insufficient free GPU memory for planned arrays");

    std::array<DeviceBuffer<T>, 3> input_factors, matrices;
    std::array<DeviceBuffer<T>, 2> input_weights, products;
    for (int p = 0; p <= header.nx; ++p) {
        const auto& plane = network.planes[p];
        std::size_t count = static_cast<std::size_t>(plane.layout.left_count) *
            plane.layout.right_count;
        input_factors[p].upload(plane.factors);
        matrices[p].allocate(count);
        slice_kernel<Ops><<<blocks_for(count), threads>>>(
            plane.layout, input_factors[p].data(), matrices[p].data(), ops);
        N29_CUDA(cudaGetLastError());
    }

    for (int s = 0; s < header.nx; ++s) {
        const auto& slab = network.slabs[s];
        input_weights[s].upload(slab.weights);
        products[s].allocate(slab.layout.count);
        weight_kernel<Ops><<<blocks_for(slab.layout.count), threads>>>(
            slab.layout, input_weights[s].data(), products[s].data(), ops);
        N29_CUDA(cudaGetLastError());
    }

    DeviceBuffer<T> result;
    result.allocate(join_blocks);
    join_kernel<Ops><<<join_blocks, threads>>>(
        header.nx, nleft, nright, matrices[0].data(), matrices[1].data(),
        header.nx == 2 ? matrices[2].data() : nullptr,
        products[0].data(), header.nx == 2 ? products[1].data() : nullptr,
        result.data(), ops);
    N29_CUDA(cudaGetLastError());
    N29_CUDA(cudaDeviceSynchronize());

    auto partials = result.download();
    T scalar = 0;
    if constexpr (std::is_same_v<T, double>) {
        // Only the final short sum is host-side, with a wider accumulator.
        long double total = 0;
        for (T piece : partials) total += piece;
        scalar = static_cast<T>(total);
    } else {
        for (T piece : partials) scalar = ops.add(scalar, piece);
    }
    print_receipt(network, "CUDA_SPLIT", scalar, planned, free_device, total_device);
}

} // namespace n29

int main(int argc, char** argv) {
    return n29::application(argc, argv, [](std::istream& input, n29::Header header) {
        if (header.modular) n29::solve_gpu(input, header, n29::ModOps{header.prime});
        else n29::solve_gpu(input, header, n29::RealOps{});
    });
}
