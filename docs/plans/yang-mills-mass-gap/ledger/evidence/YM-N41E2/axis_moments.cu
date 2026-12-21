// N41E2 draft: resident modular bilinear consumer of E1 coefficient tensors.
// Not compiled or executed. No coefficient generation or color projection here.
// The validated V0 primitives are included unchanged as one translation unit.
#include "../YM-N41D1/modular_contract.cu"
#include <initializer_list>
#include <vector>

namespace n41 {
struct HostMap {
    Size source;
    Size target;
    Size nnz;
    const U64 *row_ptr;
    const U32 *column;
    const Residue *value;
};

Size map_bytes(const HostMap &map, Size source, Size target, U32 p) {
    if (map.source != source || map.target != target ||
        source == 0 || target == 0 ||
        source > std::numeric_limits<U32>::max() ||
        map.row_ptr == nullptr ||
        (map.nnz != 0 && map.column == nullptr))
        throw InvalidInput("invalid moment axis map shape");
    if (map.row_ptr[0] != 0 || map.row_ptr[target] != map.nnz)
        throw InvalidInput("invalid moment axis map endpoints");
    for (Size row = 0; row < target; ++row)
        if (map.row_ptr[row] > map.row_ptr[row + 1] ||
            map.row_ptr[row + 1] > map.nnz)
            throw InvalidInput("invalid moment axis map offsets");
    for (Size row = 0; row < target; ++row) {
        U64 begin = map.row_ptr[row], end = map.row_ptr[row + 1];
        for (U64 i = begin; i < end; ++i) {
            if (map.column[i] >= source ||
                (i > begin && map.column[i] <= map.column[i - 1]))
                throw InvalidInput("invalid moment axis map column order");
        }
    }
    validate_residues(map.value, map.nnz, p);
    return added(multiplied(added(target, 1), sizeof(U64)),
        multiplied(map.nnz, sizeof(U32) + sizeof(Residue)));
}

struct ResidentMap {
    Size source;
    Size target;
    Device<U64> row_ptr;
    Device<U32> column;
    Device<Residue> value;
    explicit ResidentMap(const HostMap &map)
        : source(map.source), target(map.target),
          row_ptr(added(map.target, 1)), column(map.nnz), value(map.nnz) {
        row_ptr.push(map.row_ptr);
        column.push(map.column);
        value.push(map.value);
    }
};

constexpr unsigned DotThreads = 256;
constexpr Size DotTile = 4096;

// Bilinear, not Hermitian: no conjugation of either operand.
// Every partial owns a disjoint interval and a fixed reduction tree.
__global__ void dot_partials(const Residue *a, const Residue *b,
                             Residue *partials, Size count, U32 p) {
    __shared__ Residue sums[DotThreads];
    Size begin = Size(blockIdx.x) * DotTile;
    Size end = begin + DotTile;
    if (end > count) end = count;
    Residue sum{0, 0};
    for (Size i = begin + threadIdx.x; i < end; i += DotThreads)
        sum = add(sum, multiply(a[i], b[i], p), p);
    sums[threadIdx.x] = sum;
    __syncthreads();
    for (unsigned offset = DotThreads / 2; offset != 0; offset /= 2) {
        if (threadIdx.x < offset)
            sums[threadIdx.x] = add(sums[threadIdx.x],
                                    sums[threadIdx.x + offset], p);
        __syncthreads();
    }
    if (threadIdx.x == 0) partials[blockIdx.x] = sums[0];
}

U32 add_host(U32 a, U32 b, U32 p) {
    U32 sum = a + b;
    return sum >= p ? sum - p : sum;
}

using Shape = std::vector<Size>;

struct AxisStep {
    Size axis;
    const ResidentMap *map;
};

struct Work {
    U32 p;
    Device<Residue> first;
    Device<Residue> second;
    Device<Residue> saved;
    Device<Residue> partials;

    Work(U32 prime, Size work_count, Size saved_count, Size partial_count)
        : p(prime), first(work_count), second(work_count),
          saved(saved_count), partials(partial_count) {}

    const Residue *apply(const Residue *input, Shape &shape,
                         Size axis, const ResidentMap &map) {
        if (axis >= shape.size() || shape[axis] != map.source)
            throw InvalidInput("axis source does not match tensor shape");
        Size outer = 1, inner = 1;
        for (Size i = 0; i < axis; ++i)
            outer = multiplied(outer, shape[i]);
        for (Size i = axis + 1; i < shape.size(); ++i)
            inner = multiplied(inner, shape[i]);
        Size count = multiplied(multiplied(outer, map.target), inner);
        if (count > first.length)
            throw InvalidInput("axis result exceeds workspace");
        Residue *output = input == first.data ? second.data : first.data;
        unsigned blocks = unsigned(std::min(Size(MaxGrid),
                                           block_count(count, AxisThreads)));
        csr_axis<<<blocks, AxisThreads>>>(map.row_ptr.data, map.column.data,
            map.value.data, input, output, outer, map.source, map.target, inner, p);
        N41_CUDA(cudaGetLastError());
        shape[axis] = map.target;
        return output;
    }

    const Residue *sequence(const Residue *input, Shape shape,
                            std::initializer_list<AxisStep> steps) {
        const Residue *result = input;
        for (const AxisStep &step : steps)
            result = apply(result, shape, step.axis, *step.map);
        return result;
    }

    void save(const Residue *input, Size count) {
        if (count > saved.length)
            throw InvalidInput("saved mean exceeds workspace");
        N41_CUDA(cudaMemcpy(saved.data, input, multiplied(count, sizeof(Residue)),
                           cudaMemcpyDeviceToDevice));
    }

    Residue scalar(const Residue *input) {
        Residue value{};
        N41_CUDA(cudaMemcpy(&value, input, sizeof(value), cudaMemcpyDeviceToHost));
        return value;
    }

    Residue dot(const Residue *a, const Residue *b, Size count) {
        Size blocks = block_count(count, DotTile);
        if (blocks == 0 || blocks > MaxGrid || blocks > partials.length)
            throw InvalidInput("dot footprint exceeds registered local tile");
        dot_partials<<<unsigned(blocks), DotThreads>>>(a, b, partials.data, count, p);
        N41_CUDA(cudaGetLastError());
        std::vector<Residue> host(blocks);
        N41_CUDA(cudaMemcpy(host.data(), partials.data,
                           multiplied(blocks, sizeof(Residue)), cudaMemcpyDeviceToHost));
        Residue sum{};
        for (const Residue &entry : host) {
            sum.re = add_host(sum.re, entry.re, p);
            sum.im = add_host(sum.im, entry.im, p);
        }
        return sum;
    }
};

// All maps are exact canonical modular CSR data from the E1 exporter.
// H is [y,y,y,g], g fastest. Projected H is [projected,g].
// Wy,G,W0 are square bilinear Grams, my,mg are one-row mean maps.
// Outputs order M,Z,U,V,U0,V0. No trial-law normalization in this ABI.
extern "C" int n41_axis_moments(
        U32 p, Size y, Size g, Size projected,
        const Residue *h, const Residue *ph,
        const HostMap *wy, const HostMap *gg, const HostMap *w0,
        const HostMap *my, const HostMap *mg,
        Residue *out6, Size device_byte_cap) try {
    if (!prime_31(p) || y == 0 || g == 0 || projected == 0 ||
        wy == nullptr || gg == nullptr || w0 == nullptr ||
        my == nullptr || mg == nullptr || out6 == nullptr || device_byte_cap == 0)
        throw InvalidInput("invalid moment consumer argument");
    Size ycube = multiplied(multiplied(y, y), y);
    Size full = multiplied(ycube, g);
    Size proj = multiplied(projected, g);
    Size work_count = std::max(full, proj);
    Size saved_count = std::max(std::max(ycube, g), projected);
    Size partial_count = block_count(work_count, DotTile);
    if (partial_count > MaxGrid)
        throw InvalidInput("use smaller streamed moment sectors");
    Size residue_count = added(added(full, proj), multiplied(2, work_count));
    residue_count = added(added(residue_count, saved_count), partial_count);
    Size bytes = multiplied(residue_count, sizeof(Residue));
    bytes = added(bytes, map_bytes(*wy, y, y, p));
    bytes = added(bytes, map_bytes(*gg, g, g, p));
    bytes = added(bytes, map_bytes(*w0, projected, projected, p));
    bytes = added(bytes, map_bytes(*my, y, 1, p));
    bytes = added(bytes, map_bytes(*mg, g, 1, p));
    if (bytes > device_byte_cap)
        throw InvalidInput("moment consumer exceeds supplied device-byte cap");
    validate_residues(h, full, p);
    validate_residues(ph, proj, p);

    Device<Residue> original(full), projected_h(proj);
    original.push(h);
    projected_h.push(ph);
    ResidentMap W(*wy), G(*gg), W0(*w0), My(*my), Mg(*mg);
    Work work(p, work_count, saved_count, partial_count);
    const Shape open_shape{y, y, y, g};
    const Shape projected_shape{projected, g};
    const Shape g_only{1, 1, 1, g};
    const Shape y_only{y, y, y, 1};
    const Shape projected_only{projected, 1};

    // First marginalize the Y variables, keeping the entire shared g.
    work.save(work.sequence(original.data, open_shape,
                            {{0, &My}, {1, &My}, {2, &My}}), g);
    out6[0] = work.scalar(work.sequence(work.saved.data, g_only, {{3, &Mg}}));
    out6[1] = work.dot(work.saved.data,
        work.sequence(work.saved.data, g_only, {{3, &G}}), g);

    // Independent shared frames: integrate g before the three Y Grams.
    work.save(work.sequence(original.data, open_shape, {{3, &Mg}}), ycube);
    out6[2] = work.dot(work.saved.data,
        work.sequence(work.saved.data, y_only, {{0, &W}, {1, &W}, {2, &W}}),
        ycube);

    // Same shared frame: retain g and apply its Gram, plus all Y Grams.
    out6[3] = work.dot(original.data,
        work.sequence(original.data, open_shape, {{0, &W}, {1, &W},
                                                  {2, &W}, {3, &G}}), full);

    // Joint color-singlet coefficients supplied by the audited host exporter.
    work.save(work.sequence(projected_h.data, projected_shape, {{1, &Mg}}),
              projected);
    out6[4] = work.dot(work.saved.data,
        work.sequence(work.saved.data, projected_only, {{0, &W0}}), projected);
    out6[5] = work.dot(projected_h.data,
        work.sequence(projected_h.data, projected_shape, {{0, &W0}, {1, &G}}),
        proj);
    return 0;
} catch (const InvalidInput &) {
    return 2;
} catch (...) {
    return 1;
}

} // namespace n41
