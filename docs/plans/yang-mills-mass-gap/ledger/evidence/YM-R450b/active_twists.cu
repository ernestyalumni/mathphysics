// Exact mixed-incidence affine center fibers for YM-R450b.
// Link-first elimination and parity-table intersection follow R450 at 7ede6026.
#include <cuda_runtime.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Word = std::uint32_t;
using Wide = std::uint64_t;

constexpr int axes = 4;
constexpr int fields = 3;
constexpr int twist_bits = 6;
constexpr int twist_classes = 1 << twist_bits;
constexpr int word_bits = std::numeric_limits<Wide>::digits;
constexpr int maximum_sites = 24;
constexpr int maximum_links = axes * maximum_sites;
constexpr int maximum_faces = twist_bits * maximum_sites;
constexpr int face_words = (maximum_faces + word_bits - 1) / word_bits;
constexpr int trials = 256;
constexpr int block_threads = 128;
constexpr int high_link_bits = maximum_links - word_bits;
constexpr Wide high_link_mask = (Wide{1} << high_link_bits) - 1;
constexpr Wide twist_mask = twist_classes - 1;
constexpr Wide rhs_bit = Wide{1} << (high_link_bits + twist_bits);
constexpr Wide sample_stride = 0x9e3779b97f4a7c15ULL;
constexpr Wide face_stride = 0xd1b54a32d192ed03ULL;
constexpr std::array<int, 5> levels{16, 64, 128, 192, 240};
constexpr int maximum_samples = 2 + maximum_faces + twist_bits + 1 + levels.size() * trials;

using Extents = std::array<int, axes>;
constexpr std::array<Extents, 3> shapes{{
    {1, 1, 2, 2}, {2, 2, 2, 2}, {2, 2, 2, 3},
}};
constexpr std::array<std::array<int, 2>, twist_bits> planes{{
    {0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3},
}};

// A row's upper word holds the last 32 link bits, then six twist bits and RHS.
struct Equation {
    Wide lower;
    Wide upper;
};

struct Face {
    Equation links;
    Wide seam;
};

struct FaceMask {
    Wide words[face_words];
};

struct Record {
    Wide allowed;
    Word rank;
};

constexpr std::size_t pivot_cells = std::size_t{maximum_samples} * maximum_links;
constexpr std::size_t global_allocation = pivot_cells * sizeof(Equation)
    + std::size_t{maximum_samples} * (sizeof(FaceMask) + sizeof(Record));
static_assert(high_link_bits + twist_bits + 1 <= word_bits);
static_assert(twist_classes == word_bits);
static_assert(global_allocation < (std::size_t{256} << 20));

__constant__ Equation device_equations[maximum_faces];
__constant__ Wide device_even_parity[twist_classes];

void check(cudaError_t error, const char *operation) {
    if (error != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(error));
    }
}

template <class T>
class DeviceBuffer {
public:
    explicit DeviceBuffer(std::size_t count) {
        check(cudaMalloc(reinterpret_cast<void **>(&values_), count * sizeof(T)), "cudaMalloc");
    }

    DeviceBuffer(const DeviceBuffer &) = delete;
    DeviceBuffer &operator=(const DeviceBuffer &) = delete;

    ~DeviceBuffer() { cudaFree(values_); }

    T *data() const { return values_; }

private:
    T *values_ = nullptr;
};

class Geometry {
public:
    explicit Geometry(Extents extents) : extents_(extents) {
        for (int axis = axes - 1; axis >= 0; --axis) {
            stride_[axis] = volume_;
            volume_ *= extents_[axis];
        }
    }

    int volume() const { return volume_; }

    int coordinate(int site, int axis) const {
        return (site / stride_[axis]) % extents_[axis];
    }

    int shift(int site, int axis) const {
        if (high_coordinate(site, axis)) {
            return site - (extents_[axis] - 1) * stride_[axis];
        }
        return site + stride_[axis];
    }

    bool high_coordinate(int site, int axis) const {
        return coordinate(site, axis) == extents_[axis] - 1;
    }

private:
    Extents extents_;
    Extents stride_{};
    int volume_ = 1;
};

int link(int site, int axis) {
    return axes * site + axis;
}

void toggle_link(Equation &row, int column) {
    if (column < word_bits) {
        row.lower ^= Wide{1} << column;
    } else {
        row.upper ^= Wide{1} << (column - word_bits);
    }
}

void add_face(FaceMask &mask, int face) {
    mask.words[face / word_bits] |= Wide{1} << (face % word_bits);
}

Wide mix(Wide value) {
    value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31);
}

bool parity(Wide value) {
    bool odd = false;
    while (value != 0) {
        odd = !odd;
        value &= value - 1;
    }
    return odd;
}

std::vector<Face> indexed_faces(const Geometry &geometry) {
    std::vector<Face> faces;
    faces.reserve(geometry.volume() * twist_bits);
    for (int site = 0; site < geometry.volume(); ++site) {
        for (int plane = 0; plane < twist_bits; ++plane) {
            const auto [a, b] = planes[plane];
            Equation links{};
            toggle_link(links, link(site, a));
            toggle_link(links, link(geometry.shift(site, a), b));
            toggle_link(links, link(geometry.shift(site, b), a));
            toggle_link(links, link(site, b));
            const Wide seam = geometry.high_coordinate(site, a)
                && geometry.high_coordinate(site, b) ? Wide{1} << plane : 0;
            faces.push_back({links, seam});
        }
    }
    return faces;
}

Wide swap_seam_columns(Wide seam) {
    constexpr Wide pair_01 = 1;
    constexpr Wide pair_23 = Wide{1} << (twist_bits - 1);
    return (seam & ~(pair_01 | pair_23))
           | ((seam & pair_01) << (twist_bits - 1))
           | ((seam & pair_23) >> (twist_bits - 1));
}

std::vector<Equation> field_equations(const std::vector<Face> &faces, int volume,
                                      int field, bool mutant) {
    Equation edge_signs{};
    if (field != 0) {
        for (int edge = 0; edge < axes * volume; ++edge) {
            if (mix(static_cast<Wide>(edge + 1) * face_stride) & 1) {
                toggle_link(edge_signs, edge);
            }
        }
    }

    std::vector<Equation> equations;
    equations.reserve(faces.size());
    for (std::size_t p = 0; p < faces.size(); ++p) {
        const Face &face = faces[p];
        Equation row = face.links;
        bool rhs = field != 0 && (parity(face.links.lower & edge_signs.lower)
            ^ parity(face.links.upper & edge_signs.upper) ^ parity(face.seam & 37));
        if (field == 2 && p == 0) {
            rhs = !rhs;
        }
        // Build all prescribed signs from the original geometry before the swap.
        const Wide seam = mutant ? swap_seam_columns(face.seam) : face.seam;
        row.upper |= seam << high_link_bits;
        if (rhs) {
            row.upper |= rhs_bit;
        }
        equations.push_back(row);
    }
    return equations;
}

std::vector<FaceMask> active_samples(const Geometry &geometry) {
    const int face_count = geometry.volume() * twist_bits;
    std::vector<FaceMask> samples;
    samples.reserve(face_count + maximum_samples - maximum_faces);
    samples.push_back(FaceMask{});
    FaceMask all{};
    for (int p = 0; p < face_count; ++p) {
        add_face(all, p);
    }
    samples.push_back(all);
    for (int p = 0; p < face_count; ++p) {
        FaceMask singleton{};
        add_face(singleton, p);
        samples.push_back(singleton);
    }

    FaceMask combined{};
    for (int plane = 0; plane < twist_bits; ++plane) {
        FaceMask torus{};
        const auto [a, b] = planes[plane];
        for (int site = 0; site < geometry.volume(); ++site) {
            bool on_torus = true;
            for (int axis = 0; axis < axes; ++axis) {
                if (axis != a && axis != b && geometry.coordinate(site, axis) != 0) {
                    on_torus = false;
                }
            }
            if (on_torus) {
                const int p = site * twist_bits + plane;
                add_face(torus, p);
                add_face(combined, p);
            }
        }
        samples.push_back(torus);
    }
    samples.push_back(combined);

    for (int level : levels) {
        for (int j = 0; j < trials; ++j) {
            FaceMask sample{};
            for (int p = 0; p < face_count; ++p) {
                const Wide seed = static_cast<Wide>(j + 1) * sample_stride
                    + static_cast<Wide>(p + 1) * face_stride;
                if ((mix(seed) & 0xff) < static_cast<Wide>(level)) {
                    add_face(sample, p);
                }
            }
            samples.push_back(sample);
        }
    }
    if (samples.size() != static_cast<std::size_t>(face_count + maximum_samples - maximum_faces)) {
        throw std::logic_error("wrong registered sample count");
    }
    return samples;
}

std::array<Wide, twist_classes> even_parity_table() {
    std::array<Wide, twist_classes> table{};
    for (int coefficients = 0; coefficients < twist_classes; ++coefficients) {
        for (int twist = 0; twist < twist_classes; ++twist) {
            if (!parity(coefficients & twist)) {
                table[coefficients] |= Wide{1} << twist;
            }
        }
    }
    return table;
}

__device__ Wide intersect_equations(Wide allowed, Wide equations, bool odd) {
    while (allowed != 0 && equations != 0) {
        const int coefficients = twist_classes - 1 - __clzll(equations);
        equations ^= Wide{1} << coefficients;
        const Wide even = device_even_parity[coefficients];
        allowed &= odd ? ~even : even;
    }
    return allowed;
}

__device__ int pivot_column(Equation row) {
    const Wide upper_links = row.upper & high_link_mask;
    if (upper_links != 0) {
        return 2 * word_bits - 1 - __clzll(upper_links);
    }
    return row.lower == 0 ? -1 : word_bits - 1 - __clzll(row.lower);
}

__global__ void eliminate(const FaceMask *samples, Equation *pivot_workspace, Record *records,
                          int count) {
    const int sample = blockIdx.x * blockDim.x + threadIdx.x;
    if (sample >= count) {
        return;
    }
    Equation *pivots = pivot_workspace + sample * maximum_links;
    Wide occupied_lower = 0;
    Wide occupied_upper = 0;
    Word rank = 0;
    Wide even_equations = 0;
    Wide odd_equations = 0;

    for (int word = 0; word < face_words; ++word) {
        Wide active = samples[sample].words[word];
        while (active != 0) {
            const int bit = word_bits - 1 - __clzll(active);
            active ^= Wide{1} << bit;
            Equation row = device_equations[word * word_bits + bit];

            int column = pivot_column(row);
            while (column >= 0) {
                Wide &occupied = column < word_bits ? occupied_lower : occupied_upper;
                const Wide bit_of_column = Wide{1} << (column % word_bits);
                if ((occupied & bit_of_column) == 0) {
                    pivots[column] = row;
                    occupied |= bit_of_column;
                    ++rank;
                    break;
                }
                row.lower ^= pivots[column].lower;
                row.upper ^= pivots[column].upper;
                column = pivot_column(row);
            }
            if (column < 0) {
                const Wide coefficients = (row.upper >> high_link_bits) & twist_mask;
                const Wide equation = Wide{1} << coefficients;
                if (row.upper & rhs_bit) {
                    odd_equations |= equation;
                } else {
                    even_equations |= equation;
                }
            }
        }
    }

    // Only after the link rank is complete, solve the projected system.
    // A contradictory projected row permits no class without altering rank.
    Wide allowed = ~Wide{0};
    allowed = intersect_equations(allowed, even_equations, false);
    allowed = intersect_equations(allowed, odd_equations, true);
    records[sample] = {allowed, rank};
}

void run(int shape_count, bool mutant) {
    const auto parity_rows = even_parity_table();
    check(cudaMemcpyToSymbol(device_even_parity, parity_rows.data(),
                             parity_rows.size() * sizeof(Wide)),
          "upload six-bit parity table");
    const DeviceBuffer<FaceMask> gpu_samples(maximum_samples);
    const DeviceBuffer<Equation> gpu_pivots(pivot_cells);
    const DeviceBuffer<Record> gpu_records(maximum_samples);
    std::vector<Record> records(maximum_samples);

    for (int shape_id = 0; shape_id < shape_count; ++shape_id) {
        const Geometry geometry(shapes[shape_id]);
        const auto faces = indexed_faces(geometry);
        const auto samples = active_samples(geometry);
        const int count = static_cast<int>(samples.size());
        check(cudaMemcpy(gpu_samples.data(), samples.data(), samples.size() * sizeof(FaceMask),
                         cudaMemcpyHostToDevice),
              "upload frozen active subsets");
        for (int field = 0; field < fields; ++field) {
            const auto equations = field_equations(faces, geometry.volume(), field, mutant);
            check(cudaMemcpyToSymbol(device_equations, equations.data(),
                                     equations.size() * sizeof(Equation)),
                  "upload mixed-incidence rows");
            eliminate<<<(count + block_threads - 1) / block_threads, block_threads>>>(
                gpu_samples.data(), gpu_pivots.data(), gpu_records.data(), count);
            check(cudaGetLastError(), "launch mixed-incidence elimination");
            check(cudaMemcpy(records.data(), gpu_records.data(), count * sizeof(Record),
                             cudaMemcpyDeviceToHost),
                  "download mixed-incidence results");
            for (int sample = 0; sample < count; ++sample) {
                std::cout << shape_id << ' ' << field << ' ' << sample << ' '
                          << records[sample].rank << ' ' << records[sample].allowed << '\n';
            }
        }
    }
    std::cout.flush();
    if (!std::cout) {
        throw std::runtime_error("unable to write the ordered output");
    }
}
}  // namespace

int main(int argc, char **argv) {
    try {
        const bool mutant = argc == 4 && std::string(argv[2]) == "--mutant" &&
                            std::string(argv[3]) == "wrong-01-23";
        if (argc != 2 && !mutant) {
            throw std::runtime_error("usage: active_twists pilot|full [--mutant wrong-01-23]");
        }
        const std::string mode(argv[1]);
        if (mode != "pilot" && mode != "full") {
            throw std::runtime_error("mode must be pilot or full");
        }
        std::ios::sync_with_stdio(false);
        run(mode == "pilot" ? 1 : static_cast<int>(shapes.size()), mutant);
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "active_twists: " << error.what() << '\n';
        return 1;
    }
}
