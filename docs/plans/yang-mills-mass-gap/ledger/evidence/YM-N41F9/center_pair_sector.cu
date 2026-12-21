// One bounded charge sector of the N41F9 cap-two center-pair pilot.
// Compile with the E2d-pinned YM-N41E2 directory on the include path.
#include "axis_moments.cu"
#include <memory>

namespace n41 {
__global__ void f9_gather(const Residue *input, const U32 *selected,
                          Residue *output, Size rows, Size full, Size k) {
    const Size count = rows * k;
    const Size stride = Size(gridDim.x) * blockDim.x;
    for (Size index = Size(blockIdx.x) * blockDim.x + threadIdx.x;
         index < count; index += stride)
        output[index] = input[(index / k) * full + selected[index % k]];
}

// left is compact [nl,k], right is [nr,shape...]. Every map has
// rows in the opposite-charge target and columns in the source.
// selected gives the strictly increasing target positions used by left.
// Result is [nl,nr] in row-major order, with bilinear (plain transpose) GEMM.
extern "C" int n41_f9_sector_pair(
        U32 p, Size nl, Size nr, Size rank, const Size *shape,
        const HostMap *maps, Size k, const U32 *selected,
        const Residue *left, const Residue *right, Residue *out,
        Size device_byte_cap) try {
    if (!prime_31(p) || nl == 0 || nr == 0 || rank == 0 || rank > 4 ||
        shape == nullptr || maps == nullptr || k == 0 ||
        selected == nullptr || out == nullptr || device_byte_cap == 0)
        throw InvalidInput("invalid center-pair sector arguments");

    Size full = 1;
    Size map_storage = 0;
    for (Size axis = 0; axis < rank; ++axis) {
        full = multiplied(full, shape[axis]);
        map_storage = added(map_storage,
                            map_bytes(maps[axis], shape[axis], shape[axis], p));
    }
    if (full > std::numeric_limits<U32>::max() || k > full)
        throw InvalidInput("invalid compact center-pair support");
    for (Size i = 0; i < k; ++i)
        if (selected[i] >= full || (i && selected[i-1] >= selected[i]))
            throw InvalidInput("invalid center-pair gather ordering");

    const Size nl_compact = multiplied(nl, k);
    const Size nr_full = multiplied(nr, full);
    const Size nr_compact = multiplied(nr, k);
    const Size nout = multiplied(nl, nr);
    Size residue_count = added(multiplied(3, nr_full), nl_compact);
    residue_count = added(residue_count, nout);
    Size bytes = added(multiplied(residue_count, sizeof(Residue)), map_storage);
    bytes = added(bytes, multiplied(k, sizeof(U32)));
    const Size gx = block_count(nr, Tile), gy = block_count(nl, Tile);
    if (bytes > device_byte_cap || gx > MaxGrid || gy > MaxGrid)
        throw InvalidInput("center-pair sector footprint exceeds cap");

    validate_residues(left, nl_compact, p);
    validate_residues(right, nr_full, p);
    Device<Residue> dr(nr_full), first(nr_full), second(nr_full);
    Device<Residue> dl(nl_compact), result(nout);
    Device<U32> gather(k);
    std::vector<std::unique_ptr<ResidentMap>> resident;
    for (Size axis = 0; axis < rank; ++axis)
        resident.emplace_back(new ResidentMap(maps[axis]));
    dl.push(left);
    dr.push(right);
    gather.push(selected);

    const Residue *current = dr.data;
    Size outer = nr, inner = full;
    unsigned blocks = unsigned(std::min(Size(MaxGrid),
                                        block_count(nr_full, AxisThreads)));
    for (Size axis = 0; axis < rank; ++axis) {
        const ResidentMap &map = *resident[axis];
        inner /= shape[axis];
        Residue *next = current == first.data ? second.data : first.data;
        csr_axis<<<blocks, AxisThreads>>>(map.row_ptr.data, map.column.data,
            map.value.data, current, next, outer, shape[axis], shape[axis],
            inner, p);
        N41_CUDA(cudaGetLastError());
        current = next;
        outer = multiplied(outer, shape[axis]);
    }

    // The original right buffer is now dead. Reuse its prefix for the
    // compact tensor, keeping the final axis output separate.
    blocks = unsigned(std::min(Size(MaxGrid),
                               block_count(nr_compact, AxisThreads)));
    f9_gather<<<blocks, AxisThreads>>>(current, gather.data, dr.data, nr, full, k);
    N41_CUDA(cudaGetLastError());
    matrix_product<<<dim3(unsigned(gx), unsigned(gy)), dim3(Tile, Tile)>>>(
        dl.data, dr.data, result.data, nl, nr, k, p, TransposeB);
    N41_CUDA(cudaGetLastError());
    result.pull(out);
    return 0;
} catch (const InvalidInput &error) {
    std::fprintf(stderr, "%s\n", error.what());
    return 2;
} catch (...) {
    return 1;
}
} // namespace n41
