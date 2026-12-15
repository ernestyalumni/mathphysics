#include "geometry.hpp"

#include <charconv>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <string_view>
#include <vector>

extern "C" {
int lg_cuda_init(int n_sites, int d, const int* neighbors, const int* class_links,
                 const int* offsets, int n_classes, const double* plaquette_sign, void** out);
int lg_cuda_upload(void* handle, const double* links);
int lg_cuda_download(void* handle, double* links);
int lg_cuda_sweep(void* handle, int kind, double beta, std::uint64_t seed,
                  std::uint32_t sweep, std::uint32_t replica);
void lg_cuda_free(void* handle);
}

namespace {

using namespace r511;

int read_index(const char* argument, int limit) {
    const std::string_view text(argument);
    int index = -1;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), index);
    require(parsed.ec == std::errc{} && parsed.ptr == text.data() + text.size() &&
            index >= 0 && index < limit, "bad cell or replica");
    return index;
}

void check_cuda(int error, const char* stage) {
    if (error != 0) {
        throw std::runtime_error(std::string(stage) + " CUDA error " + std::to_string(error));
    }
}

struct Geometry {
    std::array<int, 2 * links> neighbors{};
    std::vector<int> active;
    std::vector<int> offsets{0};

    explicit Geometry(bool masked) {
        std::array<std::vector<int>, 2 * dimension> groups{};
        std::array<int, links> classes{};
        classes.fill(-1);
        for (int site = 0; site < sites; ++site) {
            const int mask = parity_mask(site);
            for (int axis = 0; axis < dimension; ++axis) {
                const int link = edge(site, axis);
                neighbors[2 * link] = step(site, axis, -1);
                neighbors[2 * link + 1] = step(site, axis, 1);
                if (masked && fixed(link)) continue;
                int parity = 0;
                for (int transverse = 0; transverse < dimension; ++transverse) {
                    if (transverse != axis) parity ^= (mask >> transverse) & 1;
                }
                groups[2 * axis + parity].push_back(link);
            }
        }
        for (const auto& group : groups) {
            if (group.empty()) continue;
            const int label = static_cast<int>(offsets.size()) - 1;
            for (int link : group) {
                require(classes[link] < 0, "link included twice in update classes");
                classes[link] = label;
                active.push_back(link);
            }
            offsets.push_back(static_cast<int>(active.size()));
        }
        require(active.size() == static_cast<std::size_t>(masked ? 720 : links),
                "wrong active-link count");
        for (int site = 0; site < sites; ++site) {
            for (int mu = 0; mu < dimension; ++mu) {
                const int a = edge(site, mu);
                const int plus = neighbors[2 * a + 1];
                const int minus = neighbors[2 * a];
                require((classes[a] < 0) == (masked && fixed(a)), "wrong update mask");
                require(neighbors[2 * edge(plus, mu)] == site &&
                        neighbors[2 * edge(minus, mu) + 1] == site, "wrong periodic neighbors");
                for (int nu = mu + 1; nu < dimension; ++nu) {
                    const std::array<int, 4> face{
                        a, edge(plus, nu), edge(step(site, nu, 1), mu), edge(site, nu)};
                    for (std::size_t i = 0; i < face.size(); ++i) {
                        if (classes[face[i]] < 0) continue;
                        for (std::size_t j = i + 1; j < face.size(); ++j) {
                            require(classes[face[i]] != classes[face[j]],
                                    "one update class meets a plaquette twice");
                        }
                    }
                }
            }
        }
    }
};

using CudaHandle = std::unique_ptr<void, decltype(&lg_cuda_free)>;

CudaHandle initialize(const Geometry& geometry) {
    void* raw = nullptr;
    check_cuda(lg_cuda_init(sites, dimension, geometry.neighbors.data(), geometry.active.data(),
                           geometry.offsets.data(), static_cast<int>(geometry.offsets.size() - 1),
                           nullptr, &raw), "initialize");
    return {raw, lg_cuda_free};
}

double open_uniform(std::mt19937_64& random) {
    constexpr double step = 0x1.0p-53;
    return std::min((static_cast<double>(random() >> 11) + 0.5) * step, 1.0 - step);
}

Quaternion haar(std::mt19937_64& random) {
    constexpr double two_pi = 6.283185307179586476925286766559;
    for (;;) {
        Quaternion q{};
        double norm = 0.0;
        for (std::size_t i = 0; i < q.size(); i += 2) {
            const double radius = std::sqrt(-2.0 * std::log(open_uniform(random)));
            const double angle = two_pi * open_uniform(random);
            q[i] = radius * std::cos(angle);
            q[i+1] = radius * std::sin(angle);
            norm += q[i] * q[i] + q[i+1] * q[i+1];
        }
        if (norm > 0.0) {
            const double scale = 1.0 / std::sqrt(norm);
            for (double& value : q) value *= scale;
            return q;
        }
    }
}

Field start_field(bool hot, std::uint64_t seed, const Field* rooted) {
    Field result{};
    std::mt19937_64 random(seed ^ hot_seed_tag);
    for (int link = 0; link < links; ++link) {
        Quaternion value = identity;
        if (rooted != nullptr && fixed(link)) {
            value = get(*rooted, link);
        } else if (hot) {
            value = haar(random);
        }
        set(result, link, value);
    }
    check_field(result);
    return result;
}

class Trajectory {
public:
    Trajectory(void* handle, int beta, std::uint64_t seed, int replica, const Field& start)
        : handle_(handle), beta_(beta), seed_(seed), replica_(static_cast<std::uint32_t>(replica)) {
        check_cuda(lg_cuda_upload(handle_, start.data()), "upload");
    }

    void advance(int composites) {
        for (int update = 0; update < composites; ++update) {
            for (int kind : {0, 1, 1}) {
                check_cuda(lg_cuda_sweep(handle_, kind, beta_, seed_, sweep_, replica_), "sweep");
                ++sweep_;
            }
        }
    }

    Field download() const {
        Field result{};
        check_cuda(lg_cuda_download(handle_, result.data()), "download");
        check_field(result);
        return result;
    }

private:
    void* handle_;
    int beta_;
    std::uint64_t seed_;
    std::uint32_t replica_;
    std::uint32_t sweep_ = 0;
};

struct BranchFields {
    Field start{};
    Field early_field{};
    Field late_field{};
};

BranchFields inner_branch(void* handle, int beta, std::uint64_t seed, int replica, bool hot,
                          const Field& rooted) {
    BranchFields branch;
    branch.start = start_field(hot, seed, &rooted);
    Trajectory path(handle, beta, seed, replica, branch.start);
    path.advance(early);
    branch.early_field = path.download();
    path.advance(late - early);
    branch.late_field = path.download();
    check_fixed(branch.start, rooted);
    check_fixed(branch.early_field, rooted);
    check_fixed(branch.late_field, rooted);
    return branch;
}

void check_rooted_marks(const Marks& outer_marks, const Field& rooted) {
    const auto rooted_marks = marks(rooted);
    for (int mark = 0; mark < marker_count; ++mark) {
        const int marked = edge(step(coarse_mark_site(mark), 1, 1), 2);
        require(!fixed(marked), "marked plaquette link should be free");
        require(std::abs(outer_marks[mark] - rooted_marks[mark]) <= geometry_tol,
                "rooted transformation changed marked plaquette");
        const double scalar = std::clamp(get(rooted, marked)[0], -1.0, 1.0);
        require(std::abs(rooted_marks[mark] - (1.0 - scalar) / 2.0) <= geometry_tol,
                "marked link does not encode rooted plaquette");
    }
}

void acquire(int cell, int replica) {
    const int beta = betas[cell];
    const std::uint64_t seed = seed_for(cell, replica);
    const Geometry outer_geometry(false);
    const Geometry inner_geometry(true);
    auto outer_handle = initialize(outer_geometry);
    auto inner_handle = initialize(inner_geometry);

    const Field outer_start = start_field(replica % 2 == 0, seed, nullptr);
    Trajectory outer_path(outer_handle.get(), beta, seed, replica, outer_start);
    outer_path.advance(burn);
    std::cout << "R511 " << cell << ' ' << beta << ' ' << replica << ' ' << seed
              << " 4 4 4 4 " << burn << ' ' << contexts << ' ' << stride << ' ' << early
              << ' ' << late << ' ' << marker_count << ' ' << audited.size() << '\n';
    Buffer buffer{};
    std::size_t written = 0;
    for (int context = 0; context < contexts; ++context) {
        outer_path.advance(stride);
        const Field outer = outer_path.download();
        const Field rooted = to_rooted(outer);
        check_field(rooted);
        const Marks outer_marks = marks(outer);
        check_rooted_marks(outer_marks, rooted);

        const std::uint64_t key = seed + 1000ULL + 4ULL * context;
        const auto a = inner_branch(inner_handle.get(), beta, key, replica, false, rooted);
        const auto b = inner_branch(inner_handle.get(), beta, key + 1, replica, true, rooted);
        const std::array<Marks, snapshots> recorded{
            outer_marks, marks(a.early_field), marks(b.early_field),
            marks(a.late_field), marks(b.late_field)};
        for (const auto& vector : recorded) {
            write_array(std::cout, vector, buffer);
            written += sizeof(vector);
        }

        if (std::binary_search(audited.begin(), audited.end(), context)) {
            const Field reference = copy_reference(rooted);
            check_field(reference);
            check_fixed(reference, rooted);
            check_reference_curvature(reference, rooted);
            const std::array<const Field*, field_audits> fields{
                &outer, &rooted, &reference, &a.start, &b.start, &a.early_field,
                &b.early_field, &a.late_field, &b.late_field};
            for (const auto* field : fields) {
                write_array(std::cout, *field, buffer);
                written += sizeof(*field);
            }
            const auto relative = relative_at_audit_link(rooted, reference);
            write_array(std::cout, relative, buffer);
            written += sizeof(relative);
        }
    }
    require(written == 925792, "unexpected payload byte count");
    std::cout.flush();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: r511 CELL REPLICA\n";
        return 2;
    }
    std::cout.exceptions(std::ios::badbit | std::ios::failbit);
    try {
        acquire(read_index(argv[1], static_cast<int>(r511::betas.size())), read_index(argv[2], 4));
    } catch (const std::exception& error) {
        std::cerr << "R511 sampler: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
