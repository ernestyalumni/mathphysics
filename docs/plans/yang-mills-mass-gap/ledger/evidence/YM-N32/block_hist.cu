// Exact Z2 block conditional projection histograms on a unit cube.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

using Mask = uint64_t;
using Edge = std::pair<int, int>;

static void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

struct Cycles {
    std::vector<Mask> masks;
    std::vector<int> chords;
};

static int find_root(const std::vector<int>& parent, int v) {
    while (parent[v] != v) v = parent[v];
    return v;
}

static bool forest_path(const std::vector<std::vector<std::pair<int, int>>>& adj,
                        int u, int target, int previous, Mask& mask) {
    if (u == target) return true;
    for (auto [v, e] : adj[u]) {
        if (v != previous && forest_path(adj, v, target, u, mask)) {
            mask |= Mask{1} << e;
            return true;
        }
    }
    return false;
}

static Cycles cycle_basis(int vertices, const std::vector<Edge>& edges, Mask excluded) {
    std::vector<int> parent(vertices);
    std::iota(parent.begin(), parent.end(), 0);
    std::vector<std::vector<std::pair<int, int>>> adj(vertices);
    Cycles result;
    for (int e = 0; e < int(edges.size()); ++e) {
        if (excluded & (Mask{1} << e)) continue;
        auto [u, v] = edges[e];
        int a = find_root(parent, u), b = find_root(parent, v);
        if (a == b) {
            result.chords.push_back(e);
        } else {
            parent[a] = b;
            adj[u].emplace_back(v, e);
            adj[v].emplace_back(u, e);
        }
    }
    for (int e : result.chords) {
        auto [u, v] = edges[e];
        Mask mask = Mask{1} << e;
        if (!forest_path(adj, u, v, -1, mask)) {
            throw std::runtime_error("chord forest path missing");
        }
        result.masks.push_back(mask);
    }
    return result;
}

static uint32_t project(Mask mask, const std::vector<int>& chords) {
    uint32_t result = 0;
    for (int i = 0; i < int(chords.size()); ++i) {
        result |= uint32_t((mask >> chords[i]) & 1) << i;
    }
    return result;
}

__global__ void histogram(uint32_t states, int face_count, const uint32_t* face_masks,
                          int ext_count, const uint32_t* ext_masks,
                          int active_count, const int* active_faces,
                          uint32_t* counts) {
    uint32_t s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= states) return;
    uint32_t negatives = 0;
    int defect = 0;
    for (int i = 0; i < face_count; ++i) {
        uint32_t sign = __popc(s & face_masks[i]) & 1;
        negatives |= sign << i;
        defect += sign;
    }
    uint32_t group = 0;
    for (int i = 0; i < ext_count; ++i) {
        group |= uint32_t(__popc(s & ext_masks[i]) & 1) << i;
    }
    size_t stride = (size_t{1} << ext_count) * (face_count + 1);
    size_t address = size_t(group) * (face_count + 1) + defect;
    atomicAdd(counts + address, 1u);
    for (int i = 0; i < active_count; ++i) {
        if (negatives & (uint32_t{1} << active_faces[i])) {
            atomicAdd(counts + (i + 1) * stride + address, 1u);
        }
    }
}

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("usage: block_hist DIM OUTPUT");
        int dim = std::stoi(argv[1]);
        if (dim < 2 || dim > 4) throw std::runtime_error("DIM must be 2, 3 or 4");
        int vertices = 1 << dim;
        std::vector<Edge> edges;
        int edge_index[16][16] = {};
        for (int v = 0; v < vertices; ++v) {
            for (int i = 0; i < dim; ++i) {
                if (!(v & (1 << i))) {
                    int u = v | (1 << i);
                    edge_index[v][u] = int(edges.size());
                    edges.emplace_back(v, u);
                }
            }
        }
        std::vector<Mask> faces;
        for (int i = 0; i < dim; ++i) {
            for (int j = i + 1; j < dim; ++j) {
                for (int v = 0; v < vertices; ++v) {
                    if (v & ((1 << i) | (1 << j))) continue;
                    int a = v | (1 << i), b = v | (1 << j), c = a | b;
                    faces.push_back((Mask{1} << edge_index[v][a]) |
                                    (Mask{1} << edge_index[v][b]) |
                                    (Mask{1} << edge_index[a][c]) |
                                    (Mask{1} << edge_index[b][c]));
                }
            }
        }
        Cycles full = cycle_basis(vertices, edges, 0);
        uint32_t states = uint32_t{1} << full.chords.size();
        std::vector<uint32_t> face_masks;
        for (Mask f : faces) face_masks.push_back(project(f, full.chords));

        uint32_t *d_face, *d_ext, *d_counts;
        int* d_active;
        check(cudaMalloc(&d_face, face_masks.size() * sizeof(uint32_t)));
        check(cudaMalloc(&d_ext, full.chords.size() * sizeof(uint32_t)));
        check(cudaMalloc(&d_active, faces.size() * sizeof(int)));
        check(cudaMemcpy(d_face, face_masks.data(), face_masks.size() * sizeof(uint32_t),
                         cudaMemcpyHostToDevice));
        std::ofstream out(argv[2], std::ios::binary);
        if (!out) throw std::runtime_error("cannot open output");
        for (int v = 0; v < vertices; ++v) {
            Mask block = 0;
            for (int e = 0; e < int(edges.size()); ++e) {
                if (edges[e].first == v) block |= Mask{1} << e;
            }
            if (!block) continue;
            Cycles exterior = cycle_basis(vertices, edges, block);
            std::vector<uint32_t> ext_masks;
            for (Mask mask : exterior.masks) ext_masks.push_back(project(mask, full.chords));
            std::vector<int> active;
            for (int i = 0; i < int(faces.size()); ++i) {
                if (faces[i] & block) active.push_back(i);
            }
            size_t stride = (size_t{1} << ext_masks.size()) * (faces.size() + 1);
            size_t count = stride * (active.size() + 1);
            check(cudaMalloc(&d_counts, count * sizeof(uint32_t)));
            check(cudaMemset(d_counts, 0, count * sizeof(uint32_t)));
            if (!ext_masks.empty()) {
                check(cudaMemcpy(d_ext, ext_masks.data(), ext_masks.size() * sizeof(uint32_t),
                                 cudaMemcpyHostToDevice));
            }
            if (!active.empty()) {
                check(cudaMemcpy(d_active, active.data(), active.size() * sizeof(int),
                                 cudaMemcpyHostToDevice));
            }
            histogram<<<(states + 255) / 256, 256>>>(states, int(faces.size()), d_face,
                int(ext_masks.size()), d_ext, int(active.size()), d_active, d_counts);
            check(cudaGetLastError());
            std::vector<uint32_t> host(count);
            check(cudaMemcpy(host.data(), d_counts, count * sizeof(uint32_t),
                             cudaMemcpyDeviceToHost));
            check(cudaFree(d_counts));
            uint64_t mass = std::accumulate(host.begin(), host.begin() + stride, uint64_t{0});
            if (mass != states) throw std::runtime_error("lost states");
            out.write(reinterpret_cast<const char*>(host.data()), count * sizeof(uint32_t));
            if (!out) throw std::runtime_error("output write failed");
        }
        check(cudaFree(d_face));
        check(cudaFree(d_ext));
        check(cudaFree(d_active));
        return 0;
    } catch (const std::exception& err) {
        std::cerr << err.what() << '\n';
        return 1;
    }
}
