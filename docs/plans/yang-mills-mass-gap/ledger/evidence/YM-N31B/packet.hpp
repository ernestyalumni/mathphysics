#ifndef YM_N31B_PACKET_HPP
#define YM_N31B_PACKET_HPP

#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

struct Packet {
    std::uint32_t rows = 0;
    std::uint32_t columns = 0;
    std::uint64_t entries = 0;
    std::vector<std::uint64_t> rowptr;
    std::vector<std::uint32_t> colind;
    std::vector<double> values;
    std::vector<std::uint32_t> one;
    std::vector<std::uint32_t> two;
    std::vector<std::uint32_t> energy2;
};

inline void require_packet(bool condition, const char* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

template <typename T>
inline void read_scalar(std::ifstream& input, T& value) {
    input.read(reinterpret_cast<char*>(&value), sizeof(T));
    require_packet(static_cast<bool>(input), "truncated scalar");
}

template <typename T>
inline void read_array(std::ifstream& input, std::vector<T>& values,
                       std::size_t count) {
    values.resize(count);
    const auto bytes = static_cast<std::streamsize>(count * sizeof(T));
    input.read(reinterpret_cast<char*>(values.data()), bytes);
    require_packet(static_cast<bool>(input), "truncated array");
}

inline Packet load_packet(const std::string& path) {
    const std::uint16_t test = 1;
    require_packet(*reinterpret_cast<const unsigned char*>(&test) == 1,
                   "packet requires little-endian host");
    static_assert(sizeof(double) == 8, "packet requires binary64");
    std::ifstream input(path, std::ios::binary);
    require_packet(static_cast<bool>(input), "cannot open packet");

    char magic[8] = {};
    input.read(magic, sizeof(magic));
    require_packet(static_cast<bool>(input)
                   && std::memcmp(magic, "N31Bv001", 8) == 0, "wrong packet magic");
    Packet packet;
    read_scalar(input, packet.rows);
    read_scalar(input, packet.columns);
    read_scalar(input, packet.entries);
    require_packet(packet.rows > 0 && packet.rows <= 1000000
                   && packet.columns >= 2 && packet.columns <= 10000
                   && packet.entries > 0 && packet.entries <= 10000000,
                   "unreasonable packet dimensions");
    read_array(input, packet.rowptr, static_cast<std::size_t>(packet.rows) + 1);
    read_array(input, packet.colind, packet.entries);
    read_array(input, packet.values, packet.entries);
    read_array(input, packet.one, packet.rows);
    read_array(input, packet.two, packet.rows);
    read_array(input, packet.energy2, packet.rows);
    require_packet(input.peek() == std::char_traits<char>::eof(), "trailing bytes");
    require_packet(packet.rowptr.front() == 0
                   && packet.rowptr.back() == packet.entries, "bad pointer boundary");

    for (std::uint32_t row = 0; row < packet.rows; ++row) {
        const auto begin = packet.rowptr[row];
        const auto end = packet.rowptr[row + 1];
        require_packet(begin <= end && end <= packet.entries,
                       "invalid row pointer sequence");
        const std::uint32_t one = packet.one[row];
        const std::uint32_t two = packet.two[row];
        require_packet(one <= 10000 && two <= 10000,
                       "unreasonable physical spin count");
        require_packet(packet.energy2[row] == 3 * one + 8 * two
                       && one % 2 == 0, "invalid electric label energy");
        for (std::uint64_t index = begin; index < end; ++index) {
            const auto col = packet.colind[index];
            require_packet(col < packet.columns, "column out of range");
            require_packet(index == begin || packet.colind[index - 1] < col,
                           "duplicate or nonascending column");
            const double value = packet.values[index];
            require_packet(std::isfinite(value), "nonfinite amplitude");
            if (value != 0.0) {
                const bool fundamental_band = (one == 4 && two == 0);
                require_packet(col == 0 ? fundamental_band : !fundamental_band,
                               "forbidden vacuum or band-energy amplitude");
            }
        }
    }
    return packet;
}

#endif
