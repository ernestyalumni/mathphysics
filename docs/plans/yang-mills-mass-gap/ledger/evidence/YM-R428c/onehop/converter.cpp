// Kimi K3.1 Pro via Pi. Independent oriented-record converter for L2b.
#include <algorithm>
#include <array>
#include <charconv>
#include <climits>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include <boost/multiprecision/cpp_int.hpp>
#include <boost/multiprecision/integer.hpp>

namespace {

static_assert(CHAR_BIT == 8, "8-bit bytes required");

[[noreturn]] void fail(const char* message) {
    throw std::runtime_error(message);
}

void check(bool condition, const char* message) {
    if (!condition) fail(message);
}

class Reader {
    std::ifstream input;
    std::vector<uint8_t> buffer;
    size_t position = 0;
    size_t length = 0;
    uint64_t notLoaded = 0;

public:
    uint64_t size = 0;

    explicit Reader(const char* path)
        : input(path, std::ios::binary), buffer(1u << 20) {
        check(static_cast<bool>(input), "cannot open input file");
        input.seekg(0, std::ios::end);
        check(static_cast<bool>(input), "input seek failed");
        std::streamoff end = static_cast<std::streamoff>(input.tellg());
        check(end >= 0, "input tell failed");
        size = static_cast<uint64_t>(end);
        input.seekg(0, std::ios::beg);
        check(static_cast<bool>(input), "input seek failed");
        notLoaded = size;
    }

    void read(uint8_t* destination, size_t count) {
        while (count != 0) {
            if (position == length) {
                check(notLoaded != 0, "unexpected end of file");
                size_t wanted = static_cast<size_t>(
                    std::min<uint64_t>(buffer.size(), notLoaded));
                input.read(reinterpret_cast<char*>(buffer.data()),
                           static_cast<std::streamsize>(wanted));
                check(input.gcount() == static_cast<std::streamsize>(wanted) &&
                          !input.bad(),
                      "input read failed");
                notLoaded -= wanted;
                position = 0;
                length = wanted;
            }
            size_t take = std::min(count, length - position);
            std::memcpy(destination, buffer.data() + position, take);
            destination += take;
            position += take;
            count -= take;
        }
    }

    uint32_t u32() {
        uint8_t b[4];
        read(b, 4);
        return uint32_t(b[0]) | (uint32_t(b[1]) << 8) |
               (uint32_t(b[2]) << 16) | (uint32_t(b[3]) << 24);
    }

    uint64_t u64() {
        uint8_t b[8];
        uint64_t value = 0;
        read(b, 8);
        for (unsigned k = 0; k < 8; ++k)
            value |= uint64_t(b[k]) << (8 * k);
        return value;
    }
};

class Writer {
    std::ofstream output;
    std::vector<uint8_t> buffer;
    size_t position = 0;

    void flush() {
        if (position != 0) {
            output.write(reinterpret_cast<const char*>(buffer.data()),
                         static_cast<std::streamsize>(position));
            check(static_cast<bool>(output), "output write failed");
            position = 0;
        }
    }

public:
    explicit Writer(const char* path)
        : output(path, std::ios::binary), buffer(1u << 20) {
        check(static_cast<bool>(output), "cannot open output file");
    }

    void write(const uint8_t* data, size_t count) {
        while (count != 0) {
            if (position == buffer.size()) flush();
            size_t take = std::min(count, buffer.size() - position);
            std::memcpy(buffer.data() + position, data, take);
            position += take;
            data += take;
            count -= take;
        }
    }

    void u32(uint32_t value) {
        uint8_t b[4] = {
            static_cast<uint8_t>(value),
            static_cast<uint8_t>(value >> 8),
            static_cast<uint8_t>(value >> 16),
            static_cast<uint8_t>(value >> 24)};
        write(b, 4);
    }

    void u64(uint64_t value) {
        uint8_t b[8];
        for (unsigned k = 0; k < 8; ++k)
            b[k] = static_cast<uint8_t>(value >> (8 * k));
        write(b, 8);
    }

    void finish() {
        flush();
        output.close();
        check(static_cast<bool>(output), "output close failed");
    }
};

unsigned parseUnsigned(const char* text) {
    check(text != nullptr && *text != '\0', "invalid numeric argument");
    unsigned value = 0;
    const char* end = text + std::strlen(text);
    auto result = std::from_chars(text, end, value, 10);
    check(result.ec == std::errc() && result.ptr == end,
          "invalid numeric argument");
    return value;
}

uint32_t checkedSize(size_t value) {
    check(value <= std::numeric_limits<uint32_t>::max(),
          "output count exceeds u32");
    return static_cast<uint32_t>(value);
}

template <class T>
void releaseVector(std::vector<T>& value) {
    std::vector<T>().swap(value);
}

std::vector<uint8_t> loadWeights(const char* path) {
    constexpr size_t bytes = 10 * 82 * 8;
    Reader reader(path);
    check(reader.size == bytes, "weights.bin has wrong size");
    std::vector<uint8_t> weights(bytes);
    reader.read(weights.data(), weights.size());
    for (size_t k = 0; k < 10 * 82; ++k)
        check((weights[8 * k + 7] & 0x80) == 0,
              "negative weight");
    return weights;
}

struct Record {
    uint32_t i, j;
    int32_t p;
    uint32_t q;
};

uint32_t reverseIndex(const std::vector<Record>& records,
                      const std::vector<uint32_t>& starts,
                      const Record& record) {
    uint32_t low = starts[record.j];
    uint32_t high = starts[record.j + 1];
    while (low < high) {
        uint32_t middle = low + (high - low) / 2;
        if (records[middle].j < record.i)
            low = middle + 1;
        else
            high = middle;
    }
    check(low < starts[record.j + 1] && records[low].j == record.i,
          "missing reverse record");
    return low;
}

using boost::multiprecision::uint256_t;

uint256_t integerSqrt(const uint256_t& value) {
    if (value == 0) return uint256_t(0);
    unsigned top = static_cast<unsigned>(boost::multiprecision::msb(value));
    uint256_t root = uint256_t(1) << ((top + 2) / 2);
    for (;;) {
        uint256_t next = (root + value / root) >> 1;
        if (next >= root) return root;
        root = next;
    }
}

struct RatioNode {
    uint64_t numerator = 0;
    uint64_t denominator = 0; // Zero denotes an empty slot.
    uint64_t value = 0;
};

class RatioCache {
    std::vector<RatioNode> table;
    size_t mask = 0;

    static uint64_t mix(uint64_t value) {
        value += 0x9e3779b97f4a7c15ULL;
        value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
        value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
        return value ^ (value >> 31);
    }

public:
    explicit RatioCache(size_t maximumKeys) {
        // The load factor stays at most 7/8. At the input limits this
        // table is below 385 MiB.
        size_t needed = std::max<size_t>(1, (maximumKeys * 8 + 6) / 7);
        size_t capacity = 1;
        while (capacity < needed) capacity <<= 1;
        table.resize(capacity);
        mask = capacity - 1;
    }

    uint64_t get(uint64_t numerator, uint64_t denominator) {
        uint64_t divisor = std::gcd(numerator, denominator);
        numerator /= divisor;
        denominator /= divisor;

        size_t slot = static_cast<size_t>(
            mix(numerator) ^ (mix(denominator) << 1)) & mask;

        for (size_t probes = 0; probes < table.size(); ++probes) {
            RatioNode& node = table[slot];
            if (node.denominator != 0) {
                if (node.numerator == numerator &&
                    node.denominator == denominator)
                    return node.value;
                slot = (slot + 1) & mask;
                continue;
            }

            // floor(2^60 sqrt(a/b))
            //   = isqrt(floor(a*2^120/b)).
            uint256_t shifted = (uint256_t(numerator) << 120) / denominator;
            uint256_t root = integerSqrt(shifted);
            check(root <= (uint256_t(1) << 63),
                  "normalized coefficient does not fit i64");
            uint64_t result = root.convert_to<uint64_t>();
            node = RatioNode{numerator, denominator, result};
            return result;
        }
        fail("ratio cache capacity exceeded");
    }
};

int64_t normalizedCoefficient(const Record& forward,
                              const Record& reverse,
                              RatioCache& cache) {
    int64_t p = forward.p;
    int64_t u = reverse.p;
    uint64_t ap = static_cast<uint64_t>(p < 0 ? -p : p);
    uint64_t au = static_cast<uint64_t>(u < 0 ? -u : u);
    uint64_t numerator = ap * au;
    uint64_t denominator = 144ULL * forward.q * reverse.q;
    uint64_t magnitude = cache.get(numerator, denominator);

    if (forward.p > 0) {
        check(magnitude <= static_cast<uint64_t>(
                               std::numeric_limits<int64_t>::max()),
              "normalized coefficient does not fit i64");
        return static_cast<int64_t>(magnitude);
    }
    if (magnitude == (uint64_t(1) << 63))
        return std::numeric_limits<int64_t>::min();
    return -static_cast<int64_t>(magnitude);
}

using EdgeMaps = std::array<std::array<uint8_t, 12>, 48>;

EdgeMaps makeEdgeMaps() {
    static constexpr int axes[6][3] = {
        {0, 1, 2}, {0, 2, 1}, {1, 0, 2},
        {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};

    EdgeMaps maps{};
    for (int ap = 0; ap < 6; ++ap) {
        for (int toggle = 0; toggle < 8; ++toggle) {
            auto& map = maps[ap * 8 + toggle];
            for (int edge = 0; edge < 12; ++edge) {
                int axis = edge / 4;
                int code = edge % 4;
                int a1 = (axis + 1) % 3;
                int a2 = (axis + 2) % 3;
                int vertex = ((code & 1) << a1) |
                             (((code >> 1) & 1) << a2);

                int newVertex = 0;
                for (int oldAxis = 0; oldAxis < 3; ++oldAxis)
                    newVertex |= ((vertex >> oldAxis) & 1)
                                 << axes[ap][oldAxis];
                newVertex ^= toggle;

                int newAxis = axes[ap][axis];
                int newCode =
                    ((newVertex >> ((newAxis + 1) % 3)) & 1) +
                    2 * ((newVertex >> ((newAxis + 2) % 3)) & 1);
                map[edge] = static_cast<uint8_t>(4 * newAxis + newCode);
            }
            unsigned seen = 0;
            for (uint8_t edge : map) seen |= 1u << edge;
            check(seen == 0xfff, "invalid geometry permutation");
        }
    }
    return maps;
}

uint64_t permuteWord(uint64_t word,
                     const std::array<uint8_t, 12>& map) {
    uint64_t result = 0;
    for (unsigned edge = 0; edge < 12; ++edge)
        result |= ((word >> (4 * edge)) & 0xfULL)
                  << (4 * map[edge]);
    return result;
}

} // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 7,
              "usage: converter source.bin weights.bin R D alternate.bin other_orbits.txt");

        unsigned R = parseUnsigned(argv[3]);
        unsigned D = parseUnsigned(argv[4]);
        check(R == 24 || R == 28 || R == 32, "invalid R");
        check(D == 20 || D == 24, "invalid D");
        check(D <= R - 4, "D exceeds R-4");
        unsigned limitDegree = R + 4;

        std::vector<uint8_t> weights = loadWeights(argv[2]);
        Reader source(argv[1]);
        check(source.size >= 8, "source.bin is too short");

        uint64_t originalCount64 = source.u64();
        check(originalCount64 < 810000, "too many source words");
        uint32_t originalCount = static_cast<uint32_t>(originalCount64);

        uint64_t prefixSize = 8 + 8 * originalCount64;
        check(source.size >= prefixSize, "source.bin is truncated");
        uint64_t recordBytes = source.size - prefixSize;
        check(recordBytes % 16 == 0, "misaligned directed records");
        uint64_t recordCount64 = recordBytes / 16;
        check(recordCount64 <= 27000000, "too many directed records");
        check(recordCount64 % 2 == 0, "unpaired directed records");
        uint32_t recordCount = static_cast<uint32_t>(recordCount64);

        std::vector<uint64_t> words;
        std::vector<uint8_t> degrees(originalCount);
        words.reserve(originalCount);

        for (uint32_t k = 0; k < originalCount; ++k) {
            uint64_t word = source.u64();
            check((word >> 48) == 0, "word has bits outside its 12 labels");
            check(k == 0 || word > words.back(),
                  "words are not unique and increasing");
            unsigned degree = 0;
            for (unsigned edge = 0; edge < 12; ++edge) {
                unsigned label = (word >> (4 * edge)) & 0xf;
                check(label <= 9, "edge label exceeds 9");
                degree += label;
            }
            check(degree <= 36 && degree % 2 == 0, "invalid degree");
            words.push_back(word);
            degrees[k] = static_cast<uint8_t>(degree);
        }

        uint32_t n = 0;
        for (uint8_t degree : degrees)
            if (degree <= limitDegree) ++n;

        constexpr uint32_t none = std::numeric_limits<uint32_t>::max();
        std::vector<uint32_t> toNew(originalCount, none);
        std::vector<uint64_t> selectedWords;
        std::vector<uint8_t> selectedDegrees;
        selectedWords.reserve(n);
        selectedDegrees.reserve(n);

        for (uint32_t k = 0; k < originalCount; ++k) {
            if (degrees[k] <= limitDegree) {
                toNew[k] = static_cast<uint32_t>(selectedWords.size());
                selectedWords.push_back(words[k]);
                selectedDegrees.push_back(degrees[k]);
            }
        }
        check(selectedWords.size() == n, "internal reindexing error");

        std::vector<Record> records;
        records.reserve(recordCount);
        std::vector<uint32_t> startsBySource(size_t(originalCount) + 1, 0);
        uint32_t retained = 0;
        uint32_t previousSource = 0;

        for (uint32_t k = 0; k < recordCount; ++k) {
            uint32_t i = source.u32();
            uint32_t j = source.u32();
            uint32_t pBits = source.u32();
            uint32_t q = source.u32();

            int64_t p64 = (pBits & 0x80000000u)
                              ? static_cast<int64_t>(pBits) - (int64_t(1) << 32)
                              : static_cast<int64_t>(pBits);
            check(i < originalCount && j < originalCount,
                  "record index out of range");
            check(i != j, "loop record");
            check(k == 0 || i >= previousSource,
                  "records are not ordered by source");
            previousSource = i;
            check(p64 != 0 && p64 >= -510000000LL && p64 <= 510000000LL,
                  "invalid numerator");
            check(q >= 1 && q <= 10000, "invalid denominator");

            int32_t p = static_cast<int32_t>(p64);
            records.push_back(Record{i, j, p, q});
            ++startsBySource[size_t(i) + 1];

            if (degrees[i] <= R) {
                check(degrees[j] <= limitDegree,
                      "interior column lands outside degree R+4");
                ++retained;
            }
        }

        for (uint32_t i = 0; i < originalCount; ++i) {
            check(startsBySource[size_t(i) + 1] <= 96,
                  "more than 96 records from one source");
            startsBySource[size_t(i) + 1] += startsBySource[i];
        }
        check(startsBySource[originalCount] == recordCount,
              "internal source grouping error");

        for (uint32_t i = 0; i < originalCount; ++i) {
            uint32_t first = startsBySource[i];
            uint32_t last = startsBySource[size_t(i) + 1];
            std::sort(records.begin() + first, records.begin() + last,
                      [](const Record& a, const Record& b) {
                          return a.j < b.j;
                      });
            for (uint32_t k = first + 1; k < last; ++k)
                check(records[k - 1].j != records[k].j,
                      "duplicate directed record");
        }

        for (const Record& record : records) {
            const Record& reverse =
                records[reverseIndex(records, startsBySource, record)];
            check((record.p < 0) == (reverse.p < 0),
                  "reverse record has different sign");
        }

        std::vector<uint32_t> offsets(size_t(n) + 1, 0);
        for (const Record& record : records) {
            if (degrees[record.i] <= R) {
                uint32_t row = toNew[record.j];
                check(row < n, "retained row is not selected");
                ++offsets[size_t(row) + 1];
            }
        }
        for (uint32_t row = 0; row < n; ++row)
            offsets[size_t(row) + 1] += offsets[row];
        check(offsets[n] == retained, "internal CSR size error");

        std::vector<uint32_t> columns(retained);
        std::vector<int64_t> coefficients(retained);
        std::vector<uint32_t> cursor(offsets.begin(), offsets.begin() + n);

        {
            size_t maximumRatios =
                std::min<uint32_t>(recordCount / 2, retained);
            RatioCache cache(maximumRatios);

            // Increasing original source index means increasing reindexed
            // column index, so every row is constructed in sorted order.
            for (uint32_t i = 0; i < originalCount; ++i) {
                if (degrees[i] > R) continue;
                uint32_t column = toNew[i];
                check(column < n && selectedDegrees[column] <= R,
                      "invalid retained column");

                for (uint32_t k = startsBySource[i];
                     k < startsBySource[size_t(i) + 1]; ++k) {
                    const Record& record = records[k];
                    const Record& reverse = records[
                        reverseIndex(records, startsBySource, record)];
                    int64_t value =
                        normalizedCoefficient(record, reverse, cache);

                    uint32_t row = toNew[record.j];
                    check(row < n, "invalid retained row");
                    uint32_t position = cursor[row];
                    check(position < offsets[size_t(row) + 1],
                          "CSR row overflow");
                    cursor[row] = position + 1;
                    columns[position] = column;
                    coefficients[position] = value;
                }
            }
        }

        for (uint32_t row = 0; row < n; ++row) {
            check(cursor[row] == offsets[size_t(row) + 1],
                  "CSR row underflow");
            for (uint32_t k = offsets[row] + 1;
                 k < offsets[size_t(row) + 1]; ++k)
                check(columns[k - 1] < columns[k],
                      "CSR columns are not strictly increasing");
        }

        releaseVector(records);
        releaseVector(startsBySource);
        releaseVector(words);
        releaseVector(degrees);
        releaseVector(toNew);

        EdgeMaps edgeMaps = makeEdgeMaps();
        std::unordered_map<uint64_t, uint32_t> indexOfWord;
        indexOfWord.max_load_factor(0.8f);
        indexOfWord.reserve(n);
        for (uint32_t k = 0; k < n; ++k)
            check(indexOfWord.emplace(selectedWords[k], k).second,
                  "duplicate selected word");

        std::vector<uint8_t> visited(n, 0);
        std::vector<uint32_t> members;
        members.reserve(48);
        std::vector<uint32_t> startColumns;
        std::vector<uint32_t> externalRows;
        std::vector<uint32_t> boundaryOffsets(1, 0);
        std::vector<uint32_t> boundaryMembers;
        size_t visitedCount = 0;

        for (uint32_t k = 0; k < n; ++k)
            if (selectedDegrees[k] <= D) externalRows.push_back(k);

        std::ofstream orbitText(argv[6]);
        check(static_cast<bool>(orbitText), "cannot open other_orbits.txt");

        for (uint32_t k = 0; k < n; ++k) {
            if (visited[k]) continue;
            members.clear();

            for (unsigned permutation = 0; permutation < 48; ++permutation) {
                uint64_t image =
                    permuteWord(selectedWords[k], edgeMaps[permutation]);
                auto found = indexOfWord.find(image);
                check(found != indexOfWord.end(),
                      "selected states are not closed under geometry");
                members.push_back(found->second);
            }

            std::sort(members.begin(), members.end());
            members.erase(std::unique(members.begin(), members.end()),
                          members.end());
            check(!members.empty() && members.front() == k,
                  "orbit minimum ordering failure");
            check(48 % members.size() == 0,
                  "orbit size does not divide 48");

            for (uint32_t member : members) {
                check(!visited[member], "overlapping orbits");
                check(selectedDegrees[member] == selectedDegrees[k],
                      "orbit changes degree");
                visited[member] = 1;
            }
            visitedCount += members.size();

            orbitText << static_cast<unsigned>(selectedDegrees[k]) << ' '
                      << members.size();
            for (uint32_t member : members) orbitText << ' ' << member;
            orbitText << '\n';

            if (selectedDegrees[k] <= D) startColumns.push_back(k);
            if (selectedDegrees[k] > R) {
                boundaryMembers.insert(boundaryMembers.end(),
                                       members.begin(), members.end());
                boundaryOffsets.push_back(
                    checkedSize(boundaryMembers.size()));
            }
        }

        check(visitedCount == n, "not all states were assigned to orbits");
        orbitText.close();
        check(static_cast<bool>(orbitText), "other_orbits.txt write failed");

        uint32_t g = checkedSize(startColumns.size());
        uint32_t a = checkedSize(externalRows.size());
        uint32_t h = checkedSize(boundaryOffsets.size() - 1);
        uint32_t l = checkedSize(boundaryMembers.size());

        Writer output(argv[5]);
        output.u32(n);
        output.u32(retained);
        output.u32(g);
        output.u32(a);
        output.u32(h);
        output.u32(l);
        output.u32(81);
        output.u32(10);

        for (uint32_t value : offsets) output.u32(value);
        for (uint32_t value : columns) output.u32(value);
        for (int64_t value : coefficients)
            output.u64(static_cast<uint64_t>(value));
        for (uint32_t value : startColumns) output.u32(value);
        for (uint32_t value : externalRows) output.u32(value);
        for (uint32_t value : boundaryOffsets) output.u32(value);
        for (uint32_t value : boundaryMembers) output.u32(value);
        output.write(weights.data(), weights.size());
        output.finish();

        return 0;
    } catch (const std::exception& error) {
        std::cerr << "converter: " << error.what() << '\n';
        return 1;
    } catch (...) {
        std::cerr << "converter: unknown failure\n";
        return 1;
    }
}
