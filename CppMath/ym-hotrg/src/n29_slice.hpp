#ifndef YM_N29_SLICE_HPP
#define YM_N29_SLICE_HPP

#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#ifdef __CUDACC__
#define N29_HD __host__ __device__
#else
#define N29_HD
#endif

namespace n29 {

constexpr int vertices = 4;
constexpr int max_dimension = 7;
constexpr std::size_t gpu_array_cap = 500ULL * 1024 * 1024;

struct ModOps {
    using Value = std::uint64_t;
    Value prime;

    N29_HD Value add(Value a, Value b) const {
        Value total = a + b;
        return total >= prime ? total - prime : total;
    }
    N29_HD Value mul(Value a, Value b) const {
        return (a * b) % prime;
    }
};

struct RealOps {
    using Value = double;

    N29_HD Value add(Value a, Value b) const { return a + b; }
    N29_HD Value mul(Value a, Value b) const { return a * b; }
};

struct Header {
    bool modular;
    std::uint64_t prime;
    int nx;
};

inline void require(bool condition, const std::string& reason) {
    if (!condition) throw std::runtime_error(reason);
}

template <class T>
T read_value(std::istream& input, const std::string& what) {
    T value{};
    if (!(input >> value)) throw std::runtime_error("invalid input: " + what);
    return value;
}

inline std::uint64_t read_unsigned(std::istream& input, const std::string& what) {
    auto token = read_value<std::string>(input, what);
    std::uint64_t value = 0;
    auto parsed = std::from_chars(token.data(), token.data() + token.size(), value);
    require(parsed.ec == std::errc{} && parsed.ptr == token.data() + token.size(),
            "invalid unsigned integer: " + what);
    return value;
}

inline Header read_header(std::istream& input) {
    auto mode = read_value<std::string>(input, "mode");
    auto prime = read_unsigned(input, "prime");
    int nx = read_value<int>(input, "x slab count");
    require(nx == 1 || nx == 2, "only the registered one- and two-cube geometries are allowed");
    if (mode == "MOD") {
        require(prime == 1000000007ULL || prime == 1000000009ULL,
                "modular channel must use a registered prime");
    } else {
        require(mode == "REAL" && prime == 0, "expected MOD prime or REAL 0");
    }
    return {mode == "MOD", prime, nx};
}

inline int read_dimension(std::istream& input) {
    int dim = read_value<int>(input, "edge dimension");
    require(dim >= 1 && dim <= max_dimension, "edge dimension outside registered cutoffs");
    return dim;
}

template <class T>
T read_scalar(std::istream& input, const Header& header) {
    if constexpr (std::is_same_v<T, std::uint64_t>) {
        auto value = read_unsigned(input, "modular entry");
        require(value < header.prime, "modular input is not a canonical residue");
        return value;
    } else {
        T value = read_value<T>(input, "real entry");
        require(std::isfinite(value) && value >= 0, "real input must be finite and nonnegative");
        return value;
    }
}

N29_HD inline int count_states(const int* dims) {
    int result = 1;
    for (int i = 0; i < vertices; ++i) result *= dims[i];
    return result;
}

N29_HD inline void decode_state(int ordinal, const int* dims, int* state) {
    for (int i = vertices - 1; i >= 0; --i) {
        state[i] = ordinal % dims[i];
        ordinal /= dims[i];
    }
}

struct PlaneLayout {
    int left[vertices]{}, right[vertices]{}, yz[vertices]{};
    int offsets[vertices]{};
    int left_count = 1, right_count = 1;
};

struct SlabLayout {
    int dims[vertices]{}, offsets[vertices]{};
    int count = 1;
};

N29_HD inline int vertex_offset(const PlaneLayout& layout, int i,
                                 int left, int right, int prev, int next) {
    int dprev = layout.yz[(i + vertices - 1) % vertices];
    return layout.offsets[i] +
        (((left * layout.right[i] + right) * dprev + prev) * layout.yz[i] + next);
}

template <class T>
struct Plane {
    PlaneLayout layout;
    std::vector<T> factors;
};

template <class T>
struct Slab {
    SlabLayout layout;
    std::vector<T> weights;
};

template <class T>
struct Network {
    Header header;
    std::array<Slab<T>, 2> slabs;
    std::array<Plane<T>, 3> planes;
};

template <class T>
Network<T> read_network(std::istream& input, Header header) {
    Network<T> network{};
    network.header = header;
    for (int s = 0; s < header.nx; ++s) {
        auto& slab = network.slabs[s];
        for (int i = 0; i < vertices; ++i)
            slab.layout.dims[i] = read_dimension(input);
        slab.layout.count = count_states(slab.layout.dims);
        for (int i = 0; i < vertices; ++i) {
            slab.layout.offsets[i] = static_cast<int>(slab.weights.size());
            for (int n = 0; n < slab.layout.dims[i]; ++n)
                slab.weights.push_back(read_scalar<T>(input, header));
        }
    }

    for (int p = 0; p <= header.nx; ++p) {
        auto& plane = network.planes[p];
        auto& layout = plane.layout;
        for (int i = 0; i < vertices; ++i) {
            layout.left[i] = p == 0 ? 1 : network.slabs[p - 1].layout.dims[i];
            layout.right[i] = p == header.nx ? 1 : network.slabs[p].layout.dims[i];
            layout.yz[i] = read_dimension(input);
        }
        layout.left_count = count_states(layout.left);
        layout.right_count = count_states(layout.right);
        for (int i = 0; i < vertices; ++i) {
            int expected = layout.left[i] * layout.right[i] *
                layout.yz[(i + vertices - 1) % vertices] * layout.yz[i];
            int count = read_value<int>(input, "vertex tensor count");
            require(count == expected, "vertex tensor count does not match its four dimensions");
            layout.offsets[i] = static_cast<int>(plane.factors.size());
            for (int j = 0; j < count; ++j)
                plane.factors.push_back(read_scalar<T>(input, header));
        }
    }
    std::string extra;
    require(!(input >> extra), "trailing input after the last plane");
    return network;
}

template <class Ops>
N29_HD typename Ops::Value slab_weight(
    const SlabLayout& layout, const typename Ops::Value* weights,
    int ordinal, Ops ops) {
    int state[vertices];
    decode_state(ordinal, layout.dims, state);
    typename Ops::Value result = 1;
    for (int i = 0; i < vertices; ++i)
        result = ops.mul(result, weights[layout.offsets[i] + state[i]]);
    return result;
}

inline void print_dims(const int* dims) {
    std::cout << '[';
    for (int i = 0; i < vertices; ++i) {
        if (i) std::cout << ',';
        std::cout << dims[i];
    }
    std::cout << ']';
}

template <class T>
void print_receipt(const Network<T>& network, const char* engine, T scalar,
                   std::size_t array_bytes, std::size_t free_device = 0,
                   std::size_t total_device = 0) {
    if constexpr (std::is_same_v<T, double>)
        require(std::isfinite(scalar) && scalar >= 0, "nonfinite or negative contraction");
    std::cout << std::setprecision(17)
              << "{\"engine\":\"" << engine << "\",\"mode\":\""
              << (network.header.modular ? "MOD" : "REAL")
              << "\",\"prime\":" << network.header.prime
              << ",\"nx\":" << network.header.nx << ",\"x_dims\":[";
    for (int s = 0; s < network.header.nx; ++s) {
        if (s) std::cout << ',';
        print_dims(network.slabs[s].layout.dims);
    }
    std::cout << "],\"yz_dims\":[";
    for (int p = 0; p <= network.header.nx; ++p) {
        if (p) std::cout << ',';
        print_dims(network.planes[p].layout.yz);
    }
    std::cout << "],\"slice_shapes\":[";
    for (int p = 0; p <= network.header.nx; ++p) {
        if (p) std::cout << ',';
        auto layout = network.planes[p].layout;
        std::cout << '[' << layout.left_count << ',' << layout.right_count << ']';
    }
    std::cout << "],\"array_bytes\":" << array_bytes;
    if (total_device) {
        std::cout << ",\"free_device_bytes\":" << free_device
                  << ",\"total_device_bytes\":" << total_device;
    }
    std::cout << ",\"value\":" << scalar << "}\n";
}

template <class Handler>
int application(int argc, char** argv, Handler handler) {
    try {
        require(argc <= 2, "supply one file, or use standard input");
        if (argc == 1 || std::string(argv[1]) == "-") {
            auto header = read_header(std::cin);
            handler(std::cin, header);
        } else {
            std::ifstream source(argv[1]);
            require(static_cast<bool>(source), "cannot open input file");
            auto header = read_header(source);
            handler(source, header);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "N29 contraction error: " << error.what() << '\n';
        return 1;
    }
}

} // namespace n29

#endif
