// L2b uses the Kimi L1a scalar reader. There may be interior buffer rows.
#include <algorithm>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using u8 = std::uint8_t;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using i64 = std::int64_t;
using i128 = signed __int128;
using u128 = unsigned __int128;

static_assert(CHAR_BIT == 8, "8-bit bytes required");
static_assert(sizeof(u32) == 4 && sizeof(u64) == 8, "unexpected unsigned widths");
static_assert(sizeof(i64) == 8 && std::numeric_limits<i64>::digits == 63,
              "unexpected int64_t width");
static_assert(sizeof(i128) == 16 && sizeof(u128) == 16,
              "128-bit integers required");
static_assert(sizeof(std::size_t) >= 8, "64-bit size_t required");

constexpr i64 Q = i64(1) << 60;
constexpr i128 HALF_Q = i128(1) << 59;

[[noreturn]] static void fail(const std::string& message) {
    throw std::runtime_error(message);
}

static std::size_t checked_mul(std::size_t a, std::size_t b,
                               const char* description) {
    if (a != 0 && b > std::numeric_limits<std::size_t>::max() / a)
        fail(std::string("size overflow: ") + description);
    return a * b;
}

static std::vector<u8> load_file(const char* path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) fail(std::string("cannot open input: ") + path);

    in.seekg(0, std::ios::end);
    if (!in) fail("cannot seek input");
    const std::streamoff end = in.tellg();
    if (end < 0) fail("cannot determine input size");

    const auto length = static_cast<std::uintmax_t>(end);
    if (length > std::numeric_limits<std::size_t>::max() ||
        length > static_cast<std::uintmax_t>(
                     std::numeric_limits<std::streamsize>::max()))
        fail("input file is too large");

    std::vector<u8> data(static_cast<std::size_t>(length));
    in.seekg(0, std::ios::beg);
    if (!in) fail("cannot rewind input");

    if (!data.empty()) {
        in.read(reinterpret_cast<char*>(data.data()),
                static_cast<std::streamsize>(data.size()));
        if (!in || in.gcount() != static_cast<std::streamsize>(data.size()))
            fail("truncated or unreadable input");
    }
    in.close();
    if (!in) fail("error closing input");
    return data;
}

class Reader {
public:
    explicit Reader(const std::vector<u8>& bytes) : bytes_(bytes) {}

    void require_words(std::size_t count, std::size_t width) const {
        const std::size_t left = bytes_.size() - position_;
        if (count > left / width) fail("unexpected end of input");
    }

    u32 get_u32() {
        require_words(1, 4);
        const u8* p = bytes_.data() + position_;
        position_ += 4;
        return static_cast<u32>(p[0]) |
               (static_cast<u32>(p[1]) << 8) |
               (static_cast<u32>(p[2]) << 16) |
               (static_cast<u32>(p[3]) << 24);
    }

    i64 get_i64() {
        const u64 bits = get_raw_u64();
        if (bits <= static_cast<u64>(std::numeric_limits<i64>::max()))
            return static_cast<i64>(bits);
        return -1 - static_cast<i64>(std::numeric_limits<u64>::max() - bits);
    }

    bool finished() const { return position_ == bytes_.size(); }

private:
    u64 get_raw_u64() {
        require_words(1, 8);
        const u8* p = bytes_.data() + position_;
        position_ += 8;
        u64 value = 0;
        for (unsigned j = 0; j < 8; ++j)
            value |= static_cast<u64>(p[j]) << (8 * j);
        return value;
    }

    const std::vector<u8>& bytes_;
    std::size_t position_ = 0;
};

static std::vector<u32> read_u32_array(Reader& reader, std::size_t count) {
    reader.require_words(count, 4);
    std::vector<u32> result(count);
    for (u32& value : result) value = reader.get_u32();
    return result;
}

static std::vector<i64> read_i64_array(Reader& reader, std::size_t count) {
    reader.require_words(count, 8);
    std::vector<i64> result(count);
    for (i64& value : result) value = reader.get_i64();
    return result;
}

static inline i64 round_q(i128 value) {
    if (value < 0) {
        const u128 magnitude = static_cast<u128>(-(value + 1)) + 1;
        const u128 rounded =
            (magnitude + static_cast<u128>(HALF_Q)) >> 60;
        return static_cast<i64>(-static_cast<i128>(rounded));
    }
    return static_cast<i64>((value + HALF_Q) >> 60);
}

static inline void put_u64(u8*& destination, u64 value) {
    for (unsigned j = 0; j < 8; ++j) {
        *destination++ = static_cast<u8>(value);
        value >>= 8;
    }
}

static u64 parse_count(const char* text) {
    if (text == nullptr || *text == '\0') fail("invalid COUNT");
    u64 value = 0;
    for (const char* p = text; *p != '\0'; ++p) {
        if (*p < '0' || *p > '9') fail("invalid COUNT");
        const unsigned digit = static_cast<unsigned>(*p - '0');
        if (value > (std::numeric_limits<u64>::max() - digit) / 10)
            fail("COUNT is too large");
        value = value * 10 + digit;
    }
    return value;
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: reader IN.bin OUT.bin COUNT\n";
        return 2;
    }

    try {
        const u64 requested = parse_count(argv[3]);
        std::vector<u8> file_data = load_file(argv[1]);
        Reader reader(file_data);

        const std::size_t n = reader.get_u32();
        const std::size_t m = reader.get_u32();
        const std::size_t g = reader.get_u32();
        const std::size_t a = reader.get_u32();
        const std::size_t h = reader.get_u32();
        const std::size_t l = reader.get_u32();
        const std::size_t K = reader.get_u32();
        const std::size_t B = reader.get_u32();
        const std::size_t steps = K + 1;

        if (n == 0) fail("n must be positive");
        if (a > n || l > n - a) fail("require a <= n and l <= n-a");
        if (requested > g) fail("COUNT exceeds the number of source columns");
        const std::size_t columns =
            requested == 0 ? g : static_cast<std::size_t>(requested);

        std::vector<u32> offsets = read_u32_array(reader, n + 1);
        if (offsets.front() != 0 || offsets.back() != m)
            fail("invalid CSR offset endpoints");
        for (std::size_t i = 0; i < n; ++i) {
            if (offsets[i] > offsets[i + 1])
                fail("decreasing CSR offsets");
            if (static_cast<u64>(offsets[i + 1]) - offsets[i] > 96)
                fail("CSR row exceeds 96 nonzeros");
        }

        std::vector<u32> indices = read_u32_array(reader, m);
        std::vector<i64> coefficients = read_i64_array(reader, m);
        for (u32 index : indices)
            if (index >= n) fail("CSR source index out of range");

        std::vector<u32> sources = read_u32_array(reader, g);
        for (u32 source : sources)
            if (source >= n) fail("source column out of range");

        std::vector<u32> output_rows = read_u32_array(reader, a);
        for (u32 row : output_rows)
            if (row >= n) fail("output row out of range");

        std::vector<u32> group_offsets = read_u32_array(reader, h + 1);
        if (group_offsets.front() != 0 || group_offsets.back() != l)
            fail("invalid group offset endpoints");

        std::vector<u32> group_scale(h);
        for (std::size_t group = 0; group < h; ++group) {
            const u32 begin = group_offsets[group];
            const u32 end = group_offsets[group + 1];
            if (begin > end) fail("decreasing group offsets");
            const u32 size = end - begin;
            if (size == 0 || 48 % size != 0)
                fail("group size does not divide 48");
            group_scale[group] = 48 / size;
        }

        std::vector<u32> grouped_rows = read_u32_array(reader, l);
        for (u32 row : grouped_rows)
            if (row >= n) fail("grouped row out of range");

        const std::size_t weight_count =
            checked_mul(B, steps, "weight array");
        std::vector<i64> weights = read_i64_array(reader, weight_count);
        for (i64 weight : weights)
            if (weight < 0) fail("negative weight");
        if (!reader.finished()) fail("trailing bytes in input");

        std::vector<u8>().swap(file_data);

        const std::size_t z_count = checked_mul(B, a, "output accumulator");
        const std::size_t metric_count =
            checked_mul(steps, 2, "metric array");
        const std::size_t metric_bytes =
            checked_mul(steps, 32, "metric output");
        const std::size_t z_bytes =
            checked_mul(z_count, 8, "integer output");
        if (metric_bytes >
            std::numeric_limits<std::size_t>::max() - z_bytes)
            fail("size overflow: column output");
        const std::size_t column_bytes = metric_bytes + z_bytes;
        if (column_bytes > static_cast<std::uintmax_t>(
                               std::numeric_limits<std::streamsize>::max()))
            fail("column output is too large");

        std::vector<i64> v(n), next(n);
        std::vector<i64> z(z_count);
        std::vector<u128> metrics(metric_count);
        std::vector<u8> output(column_bytes);

        std::ofstream out(argv[2], std::ios::binary | std::ios::trunc);
        if (!out) fail(std::string("cannot open output: ") + argv[2]);

        for (std::size_t column = 0; column < columns; ++column) {
            std::fill(v.begin(), v.end(), i64(0));
            v[sources[column]] = Q;
            std::size_t nonzero_count = 1;
            std::fill(z.begin(), z.end(), i64(0));

            for (std::size_t k = 0; k < steps; ++k) {
                if (nonzero_count == 0) {
                    std::fill(metrics.begin() + 2 * k, metrics.end(), u128(0));
                    break;
                }

                u128 F = 0;
                u128 O = 0;
                for (std::size_t group = 0; group < h; ++group) {
                    u128 absolute_sum = 0;
                    const std::size_t begin = group_offsets[group];
                    const std::size_t end = group_offsets[group + 1];
                    for (std::size_t p = begin; p < end; ++p) {
                        const i64 x = v[grouped_rows[p]];
                        const u64 magnitude =
                            x < 0
                                ? static_cast<u64>(-(x + 1)) + 1
                                : static_cast<u64>(x);
                        F += static_cast<u128>(magnitude) * magnitude;
                        absolute_sum += magnitude;
                    }
                    O += static_cast<u128>(group_scale[group]) *
                         absolute_sum * absolute_sum;
                }

                if (O > F * static_cast<u128>(48))
                    fail("sanity failure O > 48F at source " +
                         std::to_string(column) + ", k=" +
                         std::to_string(k));
                metrics[2 * k] = F;
                metrics[2 * k + 1] = O;

                const bool sparse = nonzero_count * 8 <= n;
                if (a != 0) {
                    if (sparse) {
                        for (std::size_t b = 0; b < B; ++b) {
                            const i64 weight = weights[b * steps + k];
                            if (weight == 0) continue;
                            i64* zb = z.data() + b * a;
                            for (std::size_t r = 0; r < a; ++r) {
                                const i64 x = v[output_rows[r]];
                                if (x == 0) continue;
                                zb[r] += round_q(static_cast<i128>(weight) *
                                                 static_cast<i128>(x));
                            }
                        }
                    } else {
                        for (std::size_t b = 0; b < B; ++b) {
                            const i64 weight = weights[b * steps + k];
                            if (weight == 0) continue;
                            i64* zb = z.data() + b * a;
                            for (std::size_t r = 0; r < a; ++r) {
                                const i64 x = v[output_rows[r]];
                                zb[r] += round_q(static_cast<i128>(weight) *
                                                 static_cast<i128>(x));
                            }
                        }
                    }
                }

                if (k + 1 == steps) break;

                const u32* js = indices.data();
                const i64* cs = coefficients.data();
                const i64* current = v.data();
                i64* updated = next.data();
                std::size_t new_nonzero_count = 0;

                if (sparse) {
                    for (std::size_t row = 0; row < n; ++row) {
                        const std::size_t end = offsets[row + 1];
                        i128 sum = 0;
                        for (std::size_t p = offsets[row]; p < end; ++p) {
                            const i64 x = current[js[p]];
                            if (x != 0)
                                sum += static_cast<i128>(cs[p]) *
                                       static_cast<i128>(x);
                        }
                        const i64 y = round_q(sum);
                        updated[row] = y;
                        new_nonzero_count += static_cast<unsigned>(y != 0);
                    }
                } else {
                    for (std::size_t row = 0; row < n; ++row) {
                        std::size_t p = offsets[row];
                        const std::size_t end = offsets[row + 1];
                        i128 sum0 = 0;
                        i128 sum1 = 0;
                        for (; p + 1 < end; p += 2) {
                            sum0 += static_cast<i128>(cs[p]) *
                                    static_cast<i128>(current[js[p]]);
                            sum1 += static_cast<i128>(cs[p + 1]) *
                                    static_cast<i128>(current[js[p + 1]]);
                        }
                        if (p < end)
                            sum0 += static_cast<i128>(cs[p]) *
                                    static_cast<i128>(current[js[p]]);
                        const i64 y = round_q(sum0 + sum1);
                        updated[row] = y;
                        new_nonzero_count += static_cast<unsigned>(y != 0);
                    }
                }

                v.swap(next);
                nonzero_count = new_nonzero_count;
            }

            u8* destination = output.data();
            for (std::size_t k = 0; k < steps; ++k) {
                const u128 F = metrics[2 * k];
                const u128 O = metrics[2 * k + 1];
                put_u64(destination, static_cast<u64>(F));
                put_u64(destination, static_cast<u64>(F >> 64));
                put_u64(destination, static_cast<u64>(O));
                put_u64(destination, static_cast<u64>(O >> 64));
            }
            for (i64 value : z)
                put_u64(destination, static_cast<u64>(value));

            if (static_cast<std::size_t>(destination - output.data()) !=
                output.size())
                fail("internal output sizing error");

            out.write(reinterpret_cast<const char*>(output.data()),
                      static_cast<std::streamsize>(output.size()));
            if (!out) fail("output write error");
            out.flush();
            if (!out) fail("output flush error");

            const std::size_t completed = column + 1;
            if (completed % 25 == 0 || completed == columns)
                std::cerr << "reader: " << completed << "/" << columns
                          << " columns\n";
        }

        out.close();
        if (!out) fail("output close error");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "reader: error: " << error.what() << '\n';
        return 1;
    }
}
