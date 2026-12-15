#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

extern "C" {
int lg_cuda_init(int n_sites, int d, const int* neighbors,
                 const int* class_links, const int* offsets, int n_classes,
                 const double* plaquette_sign, void** out);
int lg_cuda_upload(void* handle, const double* links);
int lg_cuda_download(void* handle, double* links);
int lg_cuda_sweep(void* handle, int kind, double beta, std::uint64_t seed,
                  std::uint32_t sweep, std::uint32_t replica);
void lg_cuda_free(void* handle);
}

namespace {

constexpr int burn = 4096;
constexpr int frames = 1024;
constexpr int stride = 16;
constexpr std::uint64_t hot_seed_tag = 0xa83cf6d1d03576e9ULL;
constexpr double two_pi = 6.283185307179586476925286766559;
constexpr std::array<double, 4> identity{1.0, 0.0, 0.0, 0.0};
static_assert(sizeof(double) == sizeof(std::uint64_t));
static_assert(std::numeric_limits<double>::is_iec559);
static_assert(sizeof(identity) == 4 * sizeof(double));

struct Cell {
    int dimension;
    int beta;
};
constexpr std::array<Cell, 7> cells{{
    {2, 0}, {2, 8}, {2, 32}, {4, 0}, {4, 8}, {4, 32}, {4, 128},
}};

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void check_cuda(int error, const char* stage) {
    if (error != 0) {
        throw std::runtime_error(std::string(stage) + " CUDA error " +
                                 std::to_string(error));
    }
}

int index_argument(const char* argument, int limit, const char* name) {
    const std::string_view token(argument);
    int value = -1;
    const auto parsed = std::from_chars(token.data(), token.data() + token.size(), value);
    if (parsed.ec != std::errc{} || parsed.ptr != token.data() + token.size() ||
        value < 0 || value >= limit) {
        throw std::runtime_error(std::string("invalid ") + name);
    }
    return value;
}

struct Geometry {
    int d;
    int sites;
    int links;
    std::vector<int> neighbors;
    std::vector<int> class_of;
    std::vector<int> class_links;
    std::vector<int> offsets{0};

    explicit Geometry(int dimension)
        : d(dimension), sites(1 << (2 * d)), links(sites * d),
          neighbors(2 * links), class_of(links, -1) {
        std::vector<std::vector<int>> parity_classes(2 * d);
        for (int site = 0; site < sites; ++site) {
            const int mask = base_parity(site);
            for (int mu = 0; mu < d; ++mu) {
                const int link = site * d + mu;
                neighbors[2 * link] = shifted(site, mu, 3);
                neighbors[2 * link + 1] = shifted(site, mu, 1);
                if (!is_fixed(mask, mu)) {
                    int transverse_parity = 0;
                    for (int nu = 0; nu < d; ++nu) {
                        if (nu != mu) transverse_parity ^= (mask >> nu) & 1;
                    }
                    parity_classes[2 * mu + transverse_parity].push_back(link);
                }
            }
        }

        for (const auto& group : parity_classes) {
            if (group.empty()) continue;
            const int compressed_class = static_cast<int>(offsets.size()) - 1;
            for (int link : group) {
                require(class_of[link] == -1, "duplicate free link in update classes");
                class_of[link] = compressed_class;
                class_links.push_back(link);
            }
            offsets.push_back(static_cast<int>(class_links.size()));
        }
        validate_mask();
    }

    static int shifted(int site, int mu, int step) {
        const int shift = 2 * mu;
        const int coordinate = (site >> shift) & 3;
        return (site & ~(3 << shift)) | (((coordinate + step) & 3) << shift);
    }

    int base_parity(int site) const {
        int mask = 0;
        for (int mu = 0; mu < d; ++mu) {
            mask |= ((site >> (2 * mu)) & 1) << mu;
        }
        return mask;
    }

    static bool is_fixed(int mask, int mu) {
        const int bit = 1 << mu;
        const bool first_half = (mask & bit) == 0 && (mask & (bit - 1)) == 0;
        return first_half || mask == bit;
    }

    void validate_mask() const {
        const auto expected = static_cast<std::size_t>((d - 1) * ((1 << d) - 1) * (1 << d));
        require(class_links.size() == expected && offsets.size() > 1,
                "wrong free-link count or no active update classes");
        require(offsets.front() == 0 &&
                offsets.back() == static_cast<int>(class_links.size()),
                "invalid update class offsets");
        for (std::size_t id = 0; id + 1 < offsets.size(); ++id) {
            require(offsets[id] < offsets[id + 1], "empty update class");
        }

        for (int site = 0; site < sites; ++site) {
            for (int mu = 0; mu < d; ++mu) {
                const int edge = site * d + mu;
                require((class_of[edge] == -1) == is_fixed(base_parity(site), mu),
                        "update mask differs from the rooted forest");
                const int plus_mu = neighbors[2 * edge + 1];
                for (int nu = mu + 1; nu < d; ++nu) {
                    const int plus_nu = neighbors[2 * (site * d + nu) + 1];
                    const std::array<int, 4> face{
                        edge, plus_mu * d + nu, plus_nu * d + mu, site * d + nu,
                    };
                    for (std::size_t i = 0; i < face.size(); ++i) {
                        const int active_class = class_of[face[i]];
                        if (active_class < 0) continue;
                        for (std::size_t j = i + 1; j < face.size(); ++j) {
                            require(active_class != class_of[face[j]],
                                    "two links of a plaquette share an update class");
                        }
                    }
                }
            }
        }
    }
};

double open_uniform(std::mt19937_64& random) {
    constexpr double step = 0x1.0p-53;
    return std::min((static_cast<double>(random() >> 11) + 0.5) * step, 1.0 - step);
}

std::array<double, 4> haar(std::mt19937_64& random) {
    for (;;) {
        std::array<double, 4> q{};
        double norm = 0.0;
        for (std::size_t i = 0; i < q.size(); i += 2) {
            const double radius = std::sqrt(-2.0 * std::log(open_uniform(random)));
            const double angle = two_pi * open_uniform(random);
            q[i] = radius * std::cos(angle);
            q[i + 1] = radius * std::sin(angle);
            norm += q[i] * q[i] + q[i + 1] * q[i + 1];
        }
        if (norm > 0.0) {
            const double scale = 1.0 / std::sqrt(norm);
            for (double& value : q) value *= scale;
            return q;
        }
    }
}

std::vector<double> starting_field(const Geometry& geometry, bool hot, std::uint64_t seed) {
    std::vector<double> field(4 * geometry.links, 0.0);
    std::mt19937_64 random(seed ^ hot_seed_tag);
    for (int link = 0; link < geometry.links; ++link) {
        const auto value = hot && geometry.class_of[link] >= 0 ? haar(random) : identity;
        std::copy(value.begin(), value.end(), field.begin() + 4 * link);
    }
    return field;
}

void check_frame(const Geometry& geometry, const std::vector<double>& field, int frame) {
    constexpr double unit_tolerance = 1.0e-10;
    for (int link = 0; link < geometry.links; ++link) {
        const auto* q = field.data() + 4 * link;
        if (geometry.class_of[link] < 0 &&
            std::memcmp(q, identity.data(), sizeof(identity)) != 0) {
            throw std::runtime_error("fixed link changed in frame " + std::to_string(frame) +
                                     " at link " + std::to_string(link));
        }
        double squared = 0.0;
        for (int component = 0; component < 4; ++component) {
            if (!std::isfinite(q[component])) {
                throw std::runtime_error("nonfinite link in frame " + std::to_string(frame) +
                                         " at link " + std::to_string(link));
            }
            squared += q[component] * q[component];
        }
        if (std::abs(squared - 1.0) > unit_tolerance) {
            throw std::runtime_error("nonunit link in frame " + std::to_string(frame) +
                                     " at link " + std::to_string(link));
        }
    }
}

void encode(const std::vector<double>& field, std::vector<unsigned char>& bytes) {
    for (std::size_t i = 0; i < field.size(); ++i) {
        std::uint64_t bits = 0;
        std::memcpy(&bits, &field[i], sizeof(bits));
        for (std::size_t j = 0; j < sizeof(bits); ++j) {
            bytes[i * sizeof(bits) + j] = static_cast<unsigned char>(bits >> (8 * j));
        }
    }
}

void acquire(int cell_index, int replica) {
    const Cell cell = cells[cell_index];
    const Geometry geometry(cell.dimension);
    const std::uint64_t seed = 9491000000ULL + 10000ULL * cell_index + 100ULL * replica;
    auto field = starting_field(geometry, replica % 2 == 0, seed);

    void* raw_handle = nullptr;
    check_cuda(lg_cuda_init(geometry.sites, geometry.d, geometry.neighbors.data(),
                           geometry.class_links.data(), geometry.offsets.data(),
                           static_cast<int>(geometry.offsets.size()) - 1, nullptr, &raw_handle),
               "initialize");
    std::unique_ptr<void, decltype(&lg_cuda_free)> handle(raw_handle, lg_cuda_free);
    check_cuda(lg_cuda_upload(handle.get(), field.data()), "upload");

    std::uint32_t native_sweep = 0;
    const auto composite = [&]() {
        for (int kind : {0, 1, 1}) {
            check_cuda(lg_cuda_sweep(handle.get(), kind, cell.beta, seed, native_sweep,
                                     static_cast<std::uint32_t>(replica)),
                       "sweep");
            ++native_sweep;
        }
    };
    for (int update = 0; update < burn; ++update) composite();

    std::cout << "R491 " << cell_index << ' ' << cell.dimension << ' ' << cell.beta << ' '
              << replica << ' ' << seed << ' ' << burn << ' ' << frames << ' ' << stride << '\n';
    std::vector<unsigned char> bytes(field.size() * sizeof(double));
    std::size_t written = 0;
    for (int frame = 0; frame < frames; ++frame) {
        for (int step = 0; step < stride; ++step) composite();
        check_cuda(lg_cuda_download(handle.get(), field.data()), "download");
        check_frame(geometry, field, frame);
        encode(field, bytes);
        std::cout.write(reinterpret_cast<const char*>(bytes.data()),
                        static_cast<std::streamsize>(bytes.size()));
        written += bytes.size();
    }
    require(native_sweep == 3 * (burn + frames * stride), "unexpected native sweep count");
    require(written == std::size_t(frames) * geometry.links * 4 * sizeof(double),
            "unexpected frame payload byte count");
    std::cout.flush();
    require(std::cout.good(), "incomplete frame stream");
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: r491 CELL REPLICA\n";
        return 2;
    }
    std::cout.exceptions(std::ios::badbit | std::ios::failbit);
    try {
        const int cell = index_argument(argv[1], static_cast<int>(cells.size()), "cell");
        const int replica = index_argument(argv[2], 4, "replica");
        acquire(cell, replica);
    } catch (const std::exception& error) {
        std::cerr << "R491: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
