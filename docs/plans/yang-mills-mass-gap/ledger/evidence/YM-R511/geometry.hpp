#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <istream>
#include <limits>
#include <ostream>
#include <stdexcept>

namespace r511 {

constexpr int dimension = 4;
constexpr int side = 4;
constexpr int sites = 256;
constexpr int links = sites * dimension;
constexpr int marker_count = 16;
constexpr int snapshots = 5;
constexpr int burn = 4096;
constexpr int contexts = 64;
constexpr int stride = 32;
constexpr int early = 256;
constexpr int late = 512;
constexpr int field_audits = 9;
constexpr std::array<int, 2> betas{0, 8};
constexpr std::array<int, 3> audited{0, 31, 63};
constexpr double geometry_tol = 2e-11;
constexpr double norm_tol = 1e-10;
constexpr std::uint64_t hot_seed_tag = 0xa83cf6d1d03576e9ULL;
constexpr int audit_relative_link = 4 * (1 + 4) + 0;

using Quaternion = std::array<double, 4>;
using Field = std::array<double, 4 * links>;
using Marks = std::array<double, marker_count>;
using Buffer = std::array<unsigned char, sizeof(Field)>;
constexpr Quaternion identity{1.0, 0.0, 0.0, 0.0};

static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == 8);
static_assert(sizeof(Field) == 32768 && sizeof(Marks) == 128 && sizeof(Quaternion) == 32);
static_assert(contexts * snapshots * sizeof(Marks) +
              audited.size() * (field_audits * sizeof(Field) + sizeof(Quaternion)) == 925792);

inline void require(bool accepted, const char* message) {
    if (!accepted) throw std::runtime_error(message);
}

inline std::uint64_t seed_for(int cell, int replica) {
    return 9511000000ULL + 100000ULL * cell + 10000ULL * replica;
}

inline int coordinate(int site, int axis) {
    return (site >> (2 * axis)) & 3;
}

inline int step(int site, int axis, int delta) {
    const int shift = 2 * axis;
    return (site & ~(3 << shift)) | (((coordinate(site, axis) + side + delta) & 3) << shift);
}

inline int edge(int site, int axis) {
    return dimension * site + axis;
}

inline int parity_mask(int site) {
    int mask = 0;
    for (int axis = 0; axis < dimension; ++axis) mask |= (coordinate(site, axis) & 1) << axis;
    return mask;
}

inline int root(int site) {
    return site & 0xaa;
}

inline bool forest(int link) {
    const int bit = 1 << (link % dimension);
    return (parity_mask(link / dimension) & (2 * bit - 1)) == 0;
}

inline bool prescribed(int link) {
    return parity_mask(link / dimension) == (1 << (link % dimension));
}

inline bool fixed(int link) {
    return forest(link) || prescribed(link);
}

inline Quaternion get(const Field& field, int link) {
    Quaternion q{};
    std::copy_n(field.data() + 4 * link, q.size(), q.data());
    return q;
}

inline void set(Field& field, int link, const Quaternion& q) {
    std::copy(q.begin(), q.end(), field.data() + 4 * link);
}

inline Quaternion multiply(const Quaternion& x, const Quaternion& y) {
    return {
        x[0]*y[0] - x[1]*y[1] - x[2]*y[2] - x[3]*y[3],
        x[0]*y[1] + y[0]*x[1] - (x[2]*y[3] - x[3]*y[2]),
        x[0]*y[2] + y[0]*x[2] - (x[3]*y[1] - x[1]*y[3]),
        x[0]*y[3] + y[0]*x[3] - (x[1]*y[2] - x[2]*y[1]),
    };
}

inline Quaternion inverse(const Quaternion& q) {
    return {q[0], -q[1], -q[2], -q[3]};
}

inline bool near(const Quaternion& x, const Quaternion& y) {
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (!std::isfinite(x[i]) || !std::isfinite(y[i]) ||
            std::abs(x[i] - y[i]) > geometry_tol) return false;
    }
    return true;
}

inline bool same(const Quaternion& x, const Quaternion& y) {
    return std::memcmp(x.data(), y.data(), x.size() * sizeof(double)) == 0;
}

inline void check_field(const Field& field) {
    for (int link = 0; link < links; ++link) {
        const auto q = get(field, link);
        double norm = 0.0;
        for (double component : q) {
            require(std::isfinite(component), "nonfinite quaternion");
            norm += component * component;
        }
        require(std::abs(norm - 1.0) <= norm_tol, "nonunit quaternion");
    }
}

inline void check_fixed(const Field& field, const Field& rooted) {
    for (int link = 0; link < links; ++link) {
        if (fixed(link)) require(same(get(field, link), get(rooted, link)), "fixed link changed");
    }
}

inline Quaternion loop(const Quaternion& a, const Quaternion& b, const Quaternion& c,
                       const Quaternion& d) {
    return multiply(multiply(multiply(a, b), inverse(c)), inverse(d));
}

inline Quaternion plaquette(const Field& field, int site, int mu, int nu) {
    return loop(get(field, edge(site, mu)), get(field, edge(step(site, mu, 1), nu)),
                get(field, edge(step(site, nu, 1), mu)), get(field, edge(site, nu)));
}

inline Quaternion straight_link(const Field& field, int coarse_root, int axis) {
    return multiply(get(field, edge(coarse_root, axis)),
                    get(field, edge(step(coarse_root, axis, 1), axis)));
}

inline Quaternion coarse_link(const Field& rooted, int coarse_root, int axis) {
    return get(rooted, edge(step(coarse_root, axis, 1), axis));
}

inline Field to_rooted(const Field& outer) {
    std::array<Quaternion, sites> frame{};
    for (int site = 0; site < sites; ++site) {
        const int mask = parity_mask(site);
        if (mask == 0) {
            frame[site] = identity;
        } else {
            int axis = 0;
            while ((mask & (1 << axis)) == 0) ++axis;
            const int parent = step(site, axis, -1);
            frame[site] = multiply(frame[parent], get(outer, edge(parent, axis)));
        }
    }

    Field result{};
    for (int site = 0; site < sites; ++site) {
        for (int axis = 0; axis < dimension; ++axis) {
            const int link = edge(site, axis);
            const int end = step(site, axis, 1);
            const Quaternion transformed =
                multiply(multiply(frame[site], get(outer, link)), inverse(frame[end]));
            if (forest(link)) {
                require(near(transformed, identity), "rooted forest transformation check failed");
                set(result, link, identity);
            } else if (prescribed(link)) {
                const Quaternion direct = straight_link(outer, root(site), axis);
                require(near(transformed, direct), "transformed half does not match straight product");
                set(result, link, direct);
            } else {
                set(result, link, transformed);
            }
        }
    }
    return result;
}

inline Field copy_reference(const Field& rooted) {
    Field reference{};
    for (int site = 0; site < sites; ++site) {
        const int parity = parity_mask(site);
        for (int axis = 0; axis < dimension; ++axis) {
            const auto q = (parity & (1 << axis)) == 0
                ? identity
                : coarse_link(rooted, root(site), axis);
            set(reference, edge(site, axis), q);
        }
    }
    return reference;
}

inline void check_reference_curvature(const Field& reference, const Field& rooted) {
    for (int site = 0; site < sites; ++site) {
        const int mask = parity_mask(site);
        for (int mu = 0; mu < dimension; ++mu) {
            for (int nu = mu + 1; nu < dimension; ++nu) {
                Quaternion expected = identity;
                const int both = (1 << mu) | (1 << nu);
                if ((mask & both) == both) {
                    const int base = root(site);
                    expected = loop(coarse_link(rooted, base, mu),
                                    coarse_link(rooted, step(base, mu, 2), nu),
                                    coarse_link(rooted, step(base, nu, 2), mu),
                                    coarse_link(rooted, base, nu));
                }
                require(near(plaquette(reference, site, mu, nu), expected),
                        "copied reference plaquette has wrong curvature");
            }
        }
    }
}

inline Quaternion relative_at_audit_link(const Field& rooted, const Field& reference) {
    require(!fixed(audit_relative_link), "relative audit link must be free");
    return multiply(get(rooted, audit_relative_link), inverse(get(reference, audit_relative_link)));
}

inline int coarse_mark_site(int mark) {
    int site = 0;
    for (int axis = 0; axis < dimension; ++axis) {
        site |= ((mark >> axis) & 1) << (2 * axis + 1);
    }
    return site;
}

inline Marks marks(const Field& field) {
    Marks result{};
    for (int mark = 0; mark < marker_count; ++mark) {
        const int site = coarse_mark_site(mark);
        result[mark] = 0.5 * (1.0 - std::clamp(plaquette(field, site, 1, 2)[0], -1.0, 1.0));
    }
    return result;
}

template <std::size_t N>
inline void write_array(std::ostream& out, const std::array<double, N>& values, Buffer& buffer) {
    static_assert(N * sizeof(double) <= sizeof(Buffer));
    for (std::size_t i = 0; i < N; ++i) {
        std::uint64_t bits = 0;
        std::memcpy(&bits, &values[i], sizeof(bits));
        for (std::size_t j = 0; j < sizeof(bits); ++j) {
            buffer[i * sizeof(bits) + j] = static_cast<unsigned char>(bits >> (8 * j));
        }
    }
    out.write(reinterpret_cast<const char*>(buffer.data()), N * sizeof(double));
}

template <std::size_t N>
inline void read_array(std::istream& in, std::array<double, N>& values, Buffer& buffer) {
    static_assert(N * sizeof(double) <= sizeof(Buffer));
    in.read(reinterpret_cast<char*>(buffer.data()), N * sizeof(double));
    require(static_cast<bool>(in), "truncated binary payload");
    for (std::size_t i = 0; i < N; ++i) {
        std::uint64_t bits = 0;
        for (std::size_t j = 0; j < sizeof(bits); ++j) {
            bits |= static_cast<std::uint64_t>(buffer[i * sizeof(bits) + j]) << (8 * j);
        }
        std::memcpy(&values[i], &bits, sizeof(bits));
    }
}

}  // namespace r511
