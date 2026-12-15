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
constexpr int frames = 512;
constexpr int stride = 16;
constexpr std::uint64_t hot_seed_tag = 0xa83cf6d1d03576e9ULL;
constexpr double two_pi = 6.283185307179586476925286766559;
constexpr std::array<double, 4> identity{1.0, 0.0, 0.0, 0.0};
static_assert(sizeof(double) == sizeof(std::uint64_t));
static_assert(std::numeric_limits<double>::is_iec559);
static_assert(sizeof(identity) == 4 * sizeof(double));

constexpr int dimension = 4;
constexpr std::array<int, dimension> extent{8, 4, 4, 4};
constexpr std::array<int, dimension> radix{1, 8, 32, 128};
constexpr int total_sites = radix.back() * extent.back();
constexpr int coarse_sites = total_sites / (1 << dimension);
constexpr int marks_per_frame = coarse_sites;
constexpr std::array<int, 3> betas{0, 8, 32};
constexpr std::array<int, 8> audit_frames{0, 1, 15, 31, 63, 127, 255, 511};
static_assert(total_sites == 512 && marks_per_frame == 32);
static_assert(audit_frames.back() < frames);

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
    const int d = dimension;
    const int sites = total_sites;
    const int links = sites * d;
    std::vector<int> neighbors;
    std::vector<int> class_of;
    std::vector<int> class_links;
    std::vector<int> offsets{0};
    std::array<int, marks_per_frame> mark_links{};

    Geometry() : neighbors(2 * links), class_of(links, -1) {
        std::vector<std::vector<int>> parity_classes(2 * d);
        for (int site = 0; site < sites; ++site) {
            const int mask = base_parity(site);
            for (int mu = 0; mu < d; ++mu) {
                const int link = site * d + mu;
                neighbors[2 * link] = shifted(site, mu, -1);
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
        fill_mark_links();
    }

    static int coordinate(int site, int mu) {
        return (site / radix[mu]) % extent[mu];
    }

    static int shifted(int site, int mu, int step) {
        const int old_coordinate = coordinate(site, mu);
        const int new_coordinate = (old_coordinate + extent[mu] + step) % extent[mu];
        return site + (new_coordinate - old_coordinate) * radix[mu];
    }

    int base_parity(int site) const {
        int mask = 0;
        for (int mu = 0; mu < d; ++mu) {
            mask |= (coordinate(site, mu) & 1) << mu;
        }
        return mask;
    }

    void fill_mark_links() {
        std::size_t mark = 0;
        for (int t = 0; t < extent[0] / 2; ++t) {
            for (int z = 0; z < extent[3] / 2; ++z) {
                for (int y = 0; y < extent[2] / 2; ++y) {
                    for (int x = 0; x < extent[1] / 2; ++x) {
                        const int site = 2 * t + (2 * x + 1) * radix[1] +
                                         2 * y * radix[2] + 2 * z * radix[3];
                        const int edge = site * d + 2;
                        require(base_parity(site) == (1 << 1) && class_of[edge] >= 0,
                                "incorrect or fixed marked link");
                        mark_links.at(mark++) = edge;
                    }
                }
            }
        }
        require(mark == mark_links.size(), "incorrect number of marked links");
        auto sorted_links = mark_links;
        std::sort(sorted_links.begin(), sorted_links.end());
        require(std::adjacent_find(sorted_links.begin(), sorted_links.end()) == sorted_links.end(),
                "duplicate marked links");
    }

    static bool is_fixed(int mask, int mu) {
        const int bit = 1 << mu;
        const bool first_half = (mask & bit) == 0 && (mask & (bit - 1)) == 0;
        return first_half || mask == bit;
    }

    void validate_mask() const {
        const auto expected =
            static_cast<std::size_t>((d - 1) * ((1 << d) - 1) * coarse_sites);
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
                const int minus_mu = neighbors[2 * edge];
                const int plus_mu = neighbors[2 * edge + 1];
                require(neighbors[2 * (minus_mu * d + mu) + 1] == site &&
                        neighbors[2 * (plus_mu * d + mu)] == site,
                        "inconsistent mixed-radix neighbors");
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

void write_binary64(const double* values, std::size_t count,
                    std::vector<unsigned char>& bytes) {
    const std::size_t size = count * sizeof(double);
    require(bytes.size() >= size, "binary output buffer too small");
    for (std::size_t i = 0; i < count; ++i) {
        std::uint64_t bits = 0;
        std::memcpy(&bits, &values[i], sizeof(bits));
        for (std::size_t j = 0; j < sizeof(bits); ++j) {
            bytes[i * sizeof(bits) + j] = static_cast<unsigned char>(bits >> (8 * j));
        }
    }
    std::cout.write(reinterpret_cast<const char*>(bytes.data()),
                    static_cast<std::streamsize>(size));
}

double read_mark(double scalar, int beta) {
    const double cost = 1.0 - std::clamp(scalar, -1.0, 1.0);
    return beta == 0 ? 0.5 * cost : std::min(1.0, beta * cost);
}

void acquire(int cell_index, int replica) {
    const int beta = betas[cell_index];
    const Geometry geometry;
    const std::uint64_t seed = 9504000000ULL + 10000ULL * cell_index + 100ULL * replica;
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
            check_cuda(lg_cuda_sweep(handle.get(), kind, beta, seed, native_sweep,
                                     static_cast<std::uint32_t>(replica)),
                       "sweep");
            ++native_sweep;
        }
    };
    for (int update = 0; update < burn; ++update) composite();

    std::cout << "R504 " << cell_index << ' ' << beta << ' ' << replica << ' ' << seed;
    for (int length : extent) std::cout << ' ' << length;
    std::cout << ' ' << burn << ' ' << frames << ' ' << stride << ' '
              << marks_per_frame << ' ' << audit_frames.size() << '\n';
    std::array<double, marks_per_frame> marks{};
    std::vector<unsigned char> bytes(field.size() * sizeof(double));
    std::size_t written = 0;
    std::size_t audits_written = 0;
    for (int frame = 0; frame < frames; ++frame) {
        for (int step = 0; step < stride; ++step) composite();
        check_cuda(lg_cuda_download(handle.get(), field.data()), "download");
        check_frame(geometry, field, frame);
        for (std::size_t i = 0; i < marks.size(); ++i) {
            marks[i] = read_mark(field[4 * geometry.mark_links[i]], beta);
        }
        write_binary64(marks.data(), marks.size(), bytes);
        written += marks.size() * sizeof(double);
        if (std::binary_search(audit_frames.begin(), audit_frames.end(), frame)) {
            write_binary64(field.data(), field.size(), bytes);
            written += field.size() * sizeof(double);
            ++audits_written;
        }
    }
    require(native_sweep == 3 * (burn + frames * stride), "unexpected native sweep count");
    require(audits_written == audit_frames.size(), "unexpected number of audited fields");
    require(written == 655360, "unexpected frame payload byte count");
    std::cout.flush();
    require(std::cout.good(), "incomplete frame stream");
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: r504 CELL REPLICA\n";
        return 2;
    }
    std::cout.exceptions(std::ios::badbit | std::ios::failbit);
    try {
        const int cell = index_argument(argv[1], static_cast<int>(betas.size()), "cell");
        const int replica = index_argument(argv[2], 4, "replica");
        acquire(cell, replica);
    } catch (const std::exception& error) {
        std::cerr << "R504: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
