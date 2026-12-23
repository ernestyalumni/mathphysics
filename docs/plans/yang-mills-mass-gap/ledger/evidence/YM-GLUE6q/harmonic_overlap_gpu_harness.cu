// Synthetic GLUE6q validation harness, intentionally not a production table driver.
#include "harmonic_overlap_cuda.cu"
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

static void check(cudaError_t status, const char* operation) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
    }
}

template <typename T>
class DeviceBuffer {
public:
    explicit DeviceBuffer(std::size_t count) : count_(count) {
        check(cudaMalloc(reinterpret_cast<void**>(&pointer_), count * sizeof(T)), "cudaMalloc");
    }
    ~DeviceBuffer() { if (pointer_) cudaFree(pointer_); }
    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;
    T* data() { return pointer_; }
    void upload(const std::vector<T>& values) {
        if (values.size() != count_) throw std::runtime_error("upload size mismatch");
        check(cudaMemcpy(pointer_, values.data(), count_ * sizeof(T), cudaMemcpyHostToDevice), "upload");
    }
    void download(std::vector<T>& values) {
        values.resize(count_);
        check(cudaMemcpy(values.data(), pointer_, count_ * sizeof(T), cudaMemcpyDeviceToHost), "download");
    }
private:
    std::size_t count_;
    T* pointer_ = nullptr;
};

static double read_hex(std::istream& input) {
    std::string token;
    if (!(input >> token)) throw std::runtime_error("missing binary64 token");
    char* end = nullptr;
    const double parsed = std::strtod(token.c_str(), &end);
    // strtod may set ERANGE for an exact subnormal; the frozen oracle checks
    // every actual hexadecimal input. Do not reject a valid subnormal here.
    if (end == token.c_str() || *end != '\0' || !std::isfinite(parsed)) {
        throw std::runtime_error("invalid binary64 token");
    }
    return parsed;
}

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("usage: harmonic_overlap_gpu_harness INPUT DEVICE_INDEX");
        const int device = std::stoi(argv[2]);
        if (device < 0) throw std::runtime_error("negative device index");
        check(cudaSetDevice(device), "cudaSetDevice");
        std::ifstream input(argv[1]);
        if (!input) throw std::runtime_error("cannot open exact fixture input");
        std::string schema;
        unsigned case_count = 0;
        if (!(input >> schema >> case_count) || schema != "GLUE6Q_GPU_CONTROL_V1" ||
            case_count == 0 || case_count > 64) throw std::runtime_error("invalid fixture header");
        std::cout << "case\tquery_id\tblock_size\tlower_h_hex\tupper_h_hex\tflags\n";
        std::cout << std::unitbuf;
        for (unsigned c = 0; c < case_count; ++c) {
            std::string name;
            std::uint32_t rows = 0, columns = 0, query_count = 0;
            if (!(input >> name >> rows >> columns >> query_count) || rows == 0 || rows > 1024 ||
                columns == 0 || columns > 64 || query_count == 0 || query_count > 4096) {
                throw std::runtime_error("fixture size outside registered harness limits");
            }
            const std::size_t size = static_cast<std::size_t>(rows) * columns;
            std::vector<double> lower(size), upper(size);
            for (std::size_t i = 0; i < size; ++i) {
                lower[i] = read_hex(input);
                upper[i] = read_hex(input);
            }
            std::vector<OverlapQuery> queries(query_count);
            for (std::uint32_t i = 0; i < query_count; ++i) {
                std::uint32_t id = 0;
                auto& q = queries[i];
                if (!(input >> id >> q.first >> q.second) || id != i) {
                    throw std::runtime_error("query ID/order mismatch");
                }
                q.lower_u = read_hex(input);
                q.upper_u = read_hex(input);
                q.witness_u = read_hex(input);
            }
            DeviceBuffer<double> device_lower(size), device_upper(size);
            DeviceBuffer<OverlapQuery> device_queries(query_count);
            DeviceBuffer<OverlapResult> device_results(query_count);
            device_lower.upload(lower);
            device_upper.upload(upper);
            device_queries.upload(queries);
            for (const unsigned block : {64u, 128u, 256u}) {
                harmonic_overlap_intervals<<<query_count, block>>>(device_lower.data(), device_upper.data(),
                    rows, columns, device_queries.data(), query_count, device_results.data());
                check(cudaGetLastError(), "kernel launch");
                check(cudaDeviceSynchronize(), "kernel synchronize");
                std::vector<OverlapResult> results;
                device_results.download(results);
                for (std::uint32_t i = 0; i < query_count; ++i) {
                    const auto& r = results[i];
                    std::cout << name << '\t' << i << '\t' << block << '\t'
                              << std::hexfloat << r.lower_h << '\t' << r.upper_h << '\t'
                              << std::defaultfloat << r.flags << '\n';
                }
            }
        }
        std::string extra;
        if (input >> extra) throw std::runtime_error("unexpected fixture trailing data");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
