// N29 direct CPU control. Build with c++ -O3 -std=c++17 n29_slice_cpu.cpp -o n29_slice_cpu.
#include "n29_slice.hpp"

namespace n29 {

template <class Ops>
std::vector<typename Ops::Value> direct_slice(
    const Plane<typename Ops::Value>& plane, Ops ops) {
    using T = typename Ops::Value;
    const auto& layout = plane.layout;
    std::vector<T> result(static_cast<std::size_t>(layout.left_count) * layout.right_count);
    const T* data = plane.factors.data();

    for (int l = 0; l < layout.left_count; ++l) {
        int left[vertices];
        decode_state(l, layout.left, left);
        for (int r = 0; r < layout.right_count; ++r) {
            int right[vertices];
            decode_state(r, layout.right, right);
            T sum = 0;
            // Enumerate all four ring states. Unlike the GPU algorithm,
            // do not contract either length-two pair as a matrix product.
            for (int s0 = 0; s0 < layout.yz[0]; ++s0)
                for (int s1 = 0; s1 < layout.yz[1]; ++s1)
                    for (int s2 = 0; s2 < layout.yz[2]; ++s2)
                        for (int s3 = 0; s3 < layout.yz[3]; ++s3) {
                            T a = data[vertex_offset(layout, 0, left[0], right[0], s3, s0)];
                            T b = data[vertex_offset(layout, 1, left[1], right[1], s0, s1)];
                            T c = data[vertex_offset(layout, 2, left[2], right[2], s1, s2)];
                            T d = data[vertex_offset(layout, 3, left[3], right[3], s2, s3)];
                            sum = ops.add(sum, ops.mul(ops.mul(ops.mul(a, b), c), d));
                        }
            result[static_cast<std::size_t>(l) * layout.right_count + r] = sum;
        }
    }
    return result;
}

template <class Ops>
void solve_cpu(std::istream& input, Header header, Ops ops) {
    using T = typename Ops::Value;
    auto network = read_network<T>(input, header);
    std::array<std::vector<T>, 3> matrices;
    std::array<std::vector<T>, 2> weights;
    std::size_t elements = 0;

    for (int p = 0; p <= header.nx; ++p) {
        const auto& plane = network.planes[p];
        elements += plane.factors.size() +
            static_cast<std::size_t>(plane.layout.left_count) * plane.layout.right_count;
    }
    for (int s = 0; s < header.nx; ++s)
        elements += network.slabs[s].weights.size() + network.slabs[s].layout.count;
    require(elements * sizeof(T) <= gpu_array_cap, "CPU array bound exceeds pilot cap");

    for (int p = 0; p <= header.nx; ++p)
        matrices[p] = direct_slice(network.planes[p], ops);
    for (int s = 0; s < header.nx; ++s) {
        const auto& slab = network.slabs[s];
        weights[s].resize(slab.layout.count);
        for (int index = 0; index < slab.layout.count; ++index)
            weights[s][index] = slab_weight(slab.layout, slab.weights.data(), index, ops);
    }

    T final_value = 0;
    int nleft = network.slabs[0].layout.count;
    if (header.nx == 1) {
        for (int l = 0; l < nleft; ++l) {
            T term = ops.mul(matrices[0][l], weights[0][l]);
            term = ops.mul(term, matrices[1][l]);
            final_value = ops.add(final_value, term);
        }
    } else {
        // Contract the left boundary into the middle slice first, then
        // the right boundary. The GPU reduction orders the join differently.
        int nright = network.slabs[1].layout.count;
        for (int r = 0; r < nright; ++r) {
            T left_to_middle = 0;
            for (int l = 0; l < nleft; ++l) {
                T term = ops.mul(matrices[0][l], weights[0][l]);
                auto index = static_cast<std::size_t>(l) * nright + r;
                term = ops.mul(term, matrices[1][index]);
                left_to_middle = ops.add(left_to_middle, term);
            }
            T term = ops.mul(left_to_middle, weights[1][r]);
            term = ops.mul(term, matrices[2][r]);
            final_value = ops.add(final_value, term);
        }
    }
    print_receipt(network, "CPU_DIRECT", final_value, elements * sizeof(T));
}

} // namespace n29

int main(int argc, char** argv) {
    return n29::application(argc, argv, [](std::istream& input, n29::Header header) {
        if (header.modular) n29::solve_cpu(input, header, n29::ModOps{header.prime});
        else n29::solve_cpu(input, header, n29::RealOps{});
    });
}
