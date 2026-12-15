// R450 exact active-plaquette affine fibers over the six center twist bits.
#include <cuda_runtime.h>

#include <algorithm>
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
using TwistSet = std::uint64_t;

constexpr int axes = 4;
constexpr int fields = 3;
constexpr int twist_bits = 6;
constexpr int twist_classes = 1 << twist_bits;
constexpr int maximum_length = 3;
constexpr int maximum_links = axes * maximum_length;
constexpr int maximum_faces = twist_bits * maximum_length;
constexpr int batch_rows = 1 << 15;
constexpr int block_threads = 256;
constexpr Word all_twist_bits = twist_classes - 1;
constexpr std::array<std::array<int, 2>, twist_bits> planes{{
    {0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3},
}};

struct Record {
    TwistSet allowed;
    Word rank;
};

static_assert(maximum_links + twist_bits + 1 <= std::numeric_limits<Word>::digits);
static_assert(twist_classes == std::numeric_limits<TwistSet>::digits);
static_assert(batch_rows * sizeof(Record) < (std::size_t{128} << 20));

__constant__ Word device_equations[maximum_faces];
__constant__ TwistSet device_even_parity[twist_classes];

void check(cudaError_t status, const char *operation) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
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

struct Quaternion {
    // Each component is twice its ordinary quaternion coefficient.
    int real;
    int i;
    int j;
    int k;
};

constexpr std::array<Quaternion, 6> lifts{{
    {2, 0, 0, 0},
    {0, 2, 0, 0},
    {0, 0, 2, 0},
    {0, 0, 0, 2},
    {1, 1, 1, 1},
    {1, 1, -1, 1},
}};

Quaternion conjugate(Quaternion q) {
    return {q.real, -q.i, -q.j, -q.k};
}

Quaternion product(Quaternion a, Quaternion b) {
    const std::array<int, 4> numerator{
        a.real * b.real - a.i * b.i - a.j * b.j - a.k * b.k,
        a.real * b.i + a.i * b.real + a.j * b.k - a.k * b.j,
        a.real * b.j - a.i * b.k + a.j * b.real + a.k * b.i,
        a.real * b.k + a.i * b.j - a.j * b.i + a.k * b.real,
    };
    int norm_squared = 0;
    for (int component : numerator) {
        if (component % 2 != 0) {
            throw std::logic_error("nonintegral doubled quaternion");
        }
        norm_squared += component * component;
    }
    if (norm_squared != 16) {
        throw std::logic_error("quaternion product is not unit length");
    }
    return {numerator[0] / 2, numerator[1] / 2,
            numerator[2] / 2, numerator[3] / 2};
}

int link(int site, int axis) {
    return axes * site + axis;
}

int shift(int site, int axis, int length) {
    return axis == axes - 1 ? (site + 1) % length : site;
}

bool high_coordinate(int site, int axis, int length) {
    return axis != axes - 1 || site == length - 1;
}

int twist_column(int plane, bool mutant) {
    if (mutant && (plane == 0 || plane == twist_bits - 1)) {
        return twist_bits - 1 - plane;
    }
    return plane;
}

std::array<Word, maximum_faces> face_equations(int length, int field, bool mutant) {
    std::array<Quaternion, maximum_links> field_lifts{};
    const int link_count = axes * length;
    const Word rhs_bit = Word{1} << (link_count + twist_bits);
    for (int site = 0; site < length; ++site) {
        for (int axis = 0; axis < axes; ++axis) {
            const int index = field == 0 ? 0 :
                ((2 * field + 1) * site + (field + 1) * axis + site * axis + field)
                % static_cast<int>(lifts.size());
            field_lifts[link(site, axis)] = lifts[index];
        }
    }

    std::array<Word, maximum_faces> equations{};
    for (int site = 0; site < length; ++site) {
        for (int plane = 0; plane < twist_bits; ++plane) {
            const auto [a, b] = planes[plane];
            const int p = link(site, a);
            const int q = link(shift(site, a, length), b);
            const int r = link(shift(site, b, length), a);
            const int s = link(site, b);
            // Repeated indexed links cancel over F2, even when their
            // noncommutative quaternion contributions do not cancel.
            Word row = (Word{1} << p) ^ (Word{1} << q) ^ (Word{1} << r) ^ (Word{1} << s);
            const Quaternion oriented = product(
                product(product(field_lifts[p], field_lifts[q]), conjugate(field_lifts[r])),
                conjugate(field_lifts[s]));
            if (high_coordinate(site, a, length) && high_coordinate(site, b, length)) {
                row |= Word{1} << (link_count + twist_column(plane, mutant));
            }
            if (oriented.real < 0) {
                row |= rhs_bit;
            }
            // Keep the equation even for a zero trace. Its activity weight
            // is handled independently of the exact affine-fiber oracle.
            equations[site * twist_bits + plane] = row;
        }
    }
    return equations;
}

std::array<TwistSet, twist_classes> even_parity_table() {
    std::array<TwistSet, twist_classes> table{};
    for (int coefficients = 0; coefficients < twist_classes; ++coefficients) {
        for (int twist = 0; twist < twist_classes; ++twist) {
            bool odd = false;
            for (int bits = coefficients & twist; bits != 0; bits &= bits - 1) {
                odd = !odd;
            }
            if (!odd) {
                table[coefficients] |= TwistSet{1} << twist;
            }
        }
    }
    return table;
}

__device__ TwistSet intersect_equations(TwistSet allowed, TwistSet equations, bool odd) {
    while (allowed != 0 && equations != 0) {
        const int coefficients = twist_classes - 1 - __clzll(equations);
        equations ^= TwistSet{1} << coefficients;
        const TwistSet even = device_even_parity[coefficients];
        allowed &= odd ? ~even : even;
    }
    return allowed;
}

__global__ void eliminate(Record *output, Word first, Word count, int link_count) {
    const Word index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= count) {
        return;
    }
    const Word link_mask = (Word{1} << link_count) - 1;
    const Word rhs_bit = Word{1} << (link_count + twist_bits);
    Word pivots[maximum_links]{};
    Word rank = 0;
    TwistSet even_equations = 0;
    TwistSet odd_equations = 0;

    for (Word active = first + index; active != 0; active &= active - 1) {
        const int face = __ffs(static_cast<int>(active)) - 1;
        Word row = device_equations[face];
        while ((row & link_mask) != 0) {
            const int column = __ffs(static_cast<int>(row & link_mask)) - 1;
            if (pivots[column] == 0) {
                pivots[column] = row;
                ++rank;
                break;
            }
            row ^= pivots[column];
        }
        if ((row & link_mask) == 0) {
            const Word coefficients = (row >> link_count) & all_twist_bits;
            const TwistSet equation = TwistSet{1} << coefficients;
            if (row & rhs_bit) {
                odd_equations |= equation;
            } else {
                even_equations |= equation;
            }
        }
    }

    // Solve the projected system after the link rank is complete. A
    // contradictory equation yields an empty set without changing that rank.
    TwistSet allowed = ~TwistSet{0};
    allowed = intersect_equations(allowed, even_equations, false);
    allowed = intersect_equations(allowed, odd_equations, true);
    output[index] = {allowed, rank};
}

void run(int max_length, bool mutant) {
    const auto parity = even_parity_table();
    check(cudaMemcpyToSymbol(device_even_parity, parity.data(), parity.size() * sizeof(TwistSet)),
          "upload six-bit parity table");
    const DeviceBuffer<Record> gpu(batch_rows);
    std::vector<Record> host(batch_rows);

    for (int length = 1; length <= max_length; ++length) {
        const int face_count = length * twist_bits;
        const Word masks = Word{1} << face_count;
        for (int field = 0; field < fields; ++field) {
            const auto equations = face_equations(length, field, mutant);
            check(cudaMemcpyToSymbol(device_equations, equations.data(), face_count * sizeof(Word)),
                  "upload indexed plaquette equations");
            for (Word first = 0; first < masks; first += batch_rows) {
                const Word count = std::min<Word>(batch_rows, masks - first);
                eliminate<<<(count + block_threads - 1) / block_threads, block_threads>>>(
                    gpu.data(), first, count, length * axes);
                check(cudaGetLastError(), "launch active-fiber elimination");
                check(cudaMemcpy(host.data(), gpu.data(), count * sizeof(Record),
                                 cudaMemcpyDeviceToHost),
                      "download active-fiber rows");
                for (Word i = 0; i < count; ++i) {
                    std::cout << length << ' ' << field << ' ' << first + i << ' '
                              << host[i].rank << ' ' << host[i].allowed << '\n';
                }
            }
        }
    }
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
        run(mode == "pilot" ? 2 : maximum_length, mutant);
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "active_twists: " << error.what() << '\n';
        return 1;
    }
}
