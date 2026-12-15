#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Word = std::uint32_t;
using Coordinate = std::array<int, 4>;

constexpr std::array<int, 2> sides{{4, 8}};
constexpr std::array<Word, 2> primes{{65'537, 998'244'353}};
constexpr int dimensions = 4;
constexpr int vertices = 8;
constexpr int grounded_size = vertices - 1;
constexpr int faces = 24;
constexpr int amplitudes = 6;
constexpr int sector_values = 5;
constexpr int max_root_order = 16;
constexpr int threads = 128;

__host__ __device__ Word add_mod(Word a, Word b, Word p)
{
    const Word sum = a + b;
    return sum >= p ? sum - p : sum;
}

__host__ __device__ Word subtract_mod(Word a, Word b, Word p)
{
    return a >= b ? a - b : a + p - b;
}

__host__ __device__ Word multiply_mod(Word a, Word b, Word p)
{
    return static_cast<Word>(static_cast<std::uint64_t>(a) * b % p);
}

Word power_mod(Word value, Word power, Word p)
{
    Word result = 1;
    while (power != 0) {
        if ((power & 1u) != 0) {
            result = multiply_mod(result, value, p);
        }
        power >>= 1;
        if (power != 0) {
            value = multiply_mod(value, value, p);
        }
    }
    return result;
}

struct Link {
    int axis;
    int sign;
    int exponent[dimensions];
};

Link make_link(Coordinate start, int axis, int sign)
{
    if (sign < 0) {
        --start[axis];
    }
    Link link{};
    link.axis = axis;
    link.sign = sign;
    for (int a = 0; a < dimensions; ++a) {
        link.exponent[a] = 2 * start[a] + (a == axis ? 1 : 0);
    }
    return link;
}

struct Face {
    Link links[4];
    int tail;
    int head;
    int sigma;
    int tau;
};

std::array<Face, faces> center_faces()
{
    std::array<Face, faces> result{};
    int f = 0;
    for (int a = 0; a < dimensions; ++a) {
        for (int b = a + 1; b < dimensions; ++b) {
            for (int sa = 0; sa < 2; ++sa) {
                for (int sb = 0; sb < 2; ++sb) {
                    const int sigma = 1 - 2 * sa;
                    const int tau = 1 - 2 * sb;
                    const Coordinate center{};
                    Coordinate a_end{};
                    Coordinate b_end{};
                    Coordinate corner{};
                    a_end[a] = sigma;
                    b_end[b] = tau;
                    corner[a] = sigma;
                    corner[b] = tau;
                    result[f++] = {{
                        make_link(center, a, sigma),
                        make_link(a_end, b, tau),
                        make_link(corner, a, -sigma),
                        make_link(b_end, b, -tau),
                    }, 2 * a + sa, 2 * b + sb, sigma, tau};
                }
            }
        }
    }
    if (f != faces) {
        throw std::logic_error("center graph has the wrong face count");
    }
    return result;
}

struct Field {
    Word prime;
    Word inverse_four;
    Word powers[max_root_order];
    Word grounded_inverse[grounded_size * grounded_size];
};

void invert_grounded_laplacian(Field& field, const std::array<Face, faces>& geometry)
{
    const Word p = field.prime;
    std::array<std::array<Word, 2 * grounded_size>, grounded_size> matrix{};
    std::array<int, vertices> degree{};
    for (const auto& face : geometry) {
        const int u = face.tail;
        const int v = face.head;
        ++degree[u];
        ++degree[v];
        if (u < grounded_size && v < grounded_size) {
            matrix[u][v] = subtract_mod(matrix[u][v], 1, p);
            matrix[v][u] = subtract_mod(matrix[v][u], 1, p);
        }
    }
    for (const int d : degree) {
        if (d != 6) {
            throw std::logic_error("center graph has the wrong vertex degree");
        }
    }
    for (int i = 0; i < grounded_size; ++i) {
        matrix[i][i] = static_cast<Word>(degree[i]);
        matrix[i][grounded_size + i] = 1;
    }
    for (int col = 0; col < grounded_size; ++col) {
        int pivot = col;
        while (pivot < grounded_size && matrix[pivot][col] == 0) {
            ++pivot;
        }
        if (pivot == grounded_size) {
            throw std::runtime_error("grounded center Laplacian is singular in a registered field");
        }
        std::swap(matrix[col], matrix[pivot]);
        const Word inverse = power_mod(matrix[col][col], p - 2, p);
        for (Word& entry : matrix[col]) {
            entry = multiply_mod(entry, inverse, p);
        }
        for (int row = 0; row < grounded_size; ++row) {
            if (row == col) {
                continue;
            }
            const Word coefficient = matrix[row][col];
            for (int j = 0; j < 2 * grounded_size; ++j) {
                matrix[row][j] =
                    subtract_mod(matrix[row][j], multiply_mod(coefficient, matrix[col][j], p), p);
            }
        }
    }
    for (int i = 0; i < grounded_size; ++i) {
        for (int j = 0; j < grounded_size; ++j) {
            field.grounded_inverse[i * grounded_size + j] = matrix[i][j + grounded_size];
        }
    }
}

Field make_field(Word p, int side, const std::array<Face, faces>& geometry)
{
    const int order = 2 * side;
    const auto order_word = static_cast<Word>(order);
    if ((p - 1) % order_word != 0 || order > max_root_order) {
        throw std::logic_error("registered field cannot represent the requested root");
    }
    const Word root = power_mod(3, (p - 1) / order_word, p);
    if (power_mod(root, order_word, p) != 1 || power_mod(root, order_word / 2, p) == 1) {
        throw std::runtime_error("registered root has the wrong order");
    }
    Field field{};
    field.prime = p;
    field.inverse_four = power_mod(4, p - 2, p);
    field.powers[0] = 1;
    for (int i = 1; i < order; ++i) {
        field.powers[i] = multiply_mod(field.powers[i - 1], root, p);
    }
    invert_grounded_laplacian(field, geometry);
    return field;
}

__device__ Word add_signed(Word sum, Word value, int sign, Word p)
{
    return sign > 0 ? add_mod(sum, value, p) : subtract_mod(sum, value, p);
}

__device__ int wrapped(int exponent, int order)
{
    const int residue = exponent % order;
    return residue < 0 ? residue + order : residue;
}

__device__ void link_amplitudes(const Field& field, const int* k, int order, int id,
                                bool conjugate, Word* amplitude)
{
    for (int a = 0; a < dimensions; ++a) {
        if (id < dimensions) {
            amplitude[a] = id == a ? 1 : 0;
        } else if (id == dimensions) {
            amplitude[a] = Word{1} << a;
        } else {
            const int exponent = conjugate ? -k[a] : k[a];
            amplitude[a] = subtract_mod(field.powers[wrapped(exponent, order)],
                                        field.powers[wrapped(-exponent, order)], field.prime);
        }
    }
}

__device__ Word circulation(const Face& face, const Field& field, const int* k, int order,
                            const Word* amplitude, bool conjugate)
{
    Word sum = 0;
    for (int h = 0; h < 4; ++h) {
        const Link& link = face.links[h];
        int exponent = 0;
        for (int a = 0; a < dimensions; ++a) {
            exponent += link.exponent[a] * k[a];
        }
        if (conjugate) {
            exponent = -exponent;
        }
        const Word value = multiply_mod(amplitude[link.axis], field.powers[wrapped(exponent, order)],
                                        field.prime);
        sum = add_signed(sum, value, link.sign, field.prime);
    }
    return sum;
}

__device__ void divergence(const Face* graph, const Word* alpha, Word p, Word* result)
{
    for (int v = 0; v < vertices; ++v) {
        result[v] = 0;
    }
    for (int f = 0; f < faces; ++f) {
        const int u = graph[f].tail;
        const int v = graph[f].head;
        result[u] = add_mod(result[u], alpha[f], p);
        result[v] = subtract_mod(result[v], alpha[f], p);
    }
}

__device__ bool project(const Face* graph, const Field& field, Word* alpha)
{
    const Word p = field.prime;
    Word div[vertices];
    divergence(graph, alpha, p, div);
    Word potential[vertices]{};
    for (int i = 0; i < grounded_size; ++i) {
        for (int j = 0; j < grounded_size; ++j) {
            const auto inverse = field.grounded_inverse[i * grounded_size + j];
            potential[i] = add_mod(potential[i], multiply_mod(inverse, div[j], p), p);
        }
    }
    for (int f = 0; f < faces; ++f) {
        const Word gradient = subtract_mod(potential[graph[f].tail], potential[graph[f].head], p);
        alpha[f] = subtract_mod(alpha[f], gradient, p);
    }
    divergence(graph, alpha, p, div);
    for (int v = 0; v < vertices; ++v) {
        if (div[v] != 0) {
            return false;
        }
    }
    return true;
}

__device__ void sign_coefficients(const Face* graph, const Word* alpha, const Field& field,
                                   Word* coefficients)
{
    const Word p = field.prime;
    Word sums[4]{};
    for (int f = 0; f < 4; ++f) {
        const auto sigma = graph[f].sigma;
        const auto tau = graph[f].tau;
        sums[0] = add_mod(sums[0], alpha[f], p);
        sums[1] = add_signed(sums[1], alpha[f], sigma, p);
        sums[2] = add_signed(sums[2], alpha[f], -tau, p);
        sums[3] = add_signed(sums[3], alpha[f], sigma * tau, p);
    }
    for (int k = 0; k < 4; ++k) {
        coefficients[k] = multiply_mod(sums[k], field.inverse_four, p);
    }
}

struct FourierRow {
    Word residue[2][sector_values];
    Word valid;
};

__device__ bool field_row(const Face* graph, const Field& field, const int* k, int order,
                          int amplitude, Word* values)
{
    const Word p = field.prime;
    Word u[dimensions];
    Word ubar[dimensions];
    link_amplitudes(field, k, order, amplitude, false, u);
    link_amplitudes(field, k, order, amplitude, true, ubar);
    Word alpha[faces];
    Word conjugate[faces];
    Word fine_norm = 0;
    for (int f = 0; f < faces; ++f) {
        alpha[f] = circulation(graph[f], field, k, order, u, false);
        conjugate[f] = circulation(graph[f], field, k, order, ubar, true);
        if (graph[f].sigma == 1 && graph[f].tau == 1) {
            fine_norm = add_mod(fine_norm, multiply_mod(alpha[f], conjugate[f], p), p);
        }
    }

    const bool projected = project(graph, field, alpha);
    const bool conjugate_projected = project(graph, field, conjugate);
    Word a_norm = 0;
    Word b_norm = 0;
    Word c_norm = 0;
    Word edge_norm = 0;
    for (int f = 0; f < faces; f += 4) {
        Word coefficient[4];
        Word coefficient_bar[4];
        sign_coefficients(graph + f, alpha + f, field, coefficient);
        sign_coefficients(graph + f, conjugate + f, field, coefficient_bar);
        a_norm = add_mod(a_norm, multiply_mod(coefficient[0], coefficient_bar[0], p), p);
        b_norm = add_mod(b_norm, multiply_mod(coefficient[1], coefficient_bar[1], p), p);
        b_norm = add_mod(b_norm, multiply_mod(coefficient[2], coefficient_bar[2], p), p);
        c_norm = add_mod(c_norm, multiply_mod(coefficient[3], coefficient_bar[3], p), p);
        for (int offset = 0; offset < 4; ++offset) {
            edge_norm = add_mod(edge_norm, multiply_mod(alpha[f + offset], conjugate[f + offset], p),
                                p);
        }
    }
    const Word coefficient_norm = add_mod(add_mod(a_norm, b_norm, p), c_norm, p);
    Word weighted = multiply_mod(33, fine_norm, p);
    weighted = add_mod(weighted, multiply_mod(2, a_norm, p), p);
    weighted = add_mod(weighted, multiply_mod(3, b_norm, p), p);
    weighted = add_mod(weighted, multiply_mod(5, c_norm, p), p);
    values[0] = fine_norm;
    values[1] = a_norm;
    values[2] = b_norm;
    values[3] = c_norm;
    values[4] = multiply_mod(weighted, field.inverse_four, p);
    return projected && conjugate_projected && edge_norm == multiply_mod(4, coefficient_norm, p);
}

__global__ void fourier_rows(const Face* graph, const Field* fields, int side, int count,
                             FourierRow* rows)
{
    const int index = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (index >= count) {
        return;
    }
    int momentum = index / amplitudes;
    const int amplitude = index % amplitudes;
    int k[dimensions];
    for (int a = dimensions - 1; a >= 0; --a) {
        k[a] = momentum % side;
        momentum /= side;
    }

    FourierRow& row = rows[index];
    const bool first = field_row(graph, fields[0], k, 2 * side, amplitude, row.residue[0]);
    const bool second = field_row(graph, fields[1], k, 2 * side, amplitude, row.residue[1]);
    row.valid = first && second ? 1 : 0;
}

void check_cuda(cudaError_t error, const char* action)
{
    if (error != cudaSuccess) {
        throw std::runtime_error(std::string(action) + " failed: " + cudaGetErrorString(error));
    }
}

template <class Value>
class DeviceBuffer {
public:
    explicit DeviceBuffer(std::size_t count)
    {
        check_cuda(cudaMalloc(reinterpret_cast<void**>(&data_), count * sizeof(Value)),
                   "cudaMalloc");
    }

    ~DeviceBuffer()
    {
        cudaFree(data_);
    }

    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;

    Value* data() const
    {
        return data_;
    }

private:
    Value* data_ = nullptr;
};

std::vector<FourierRow> read_side(int side)
{
    const int count = side * side * side * side * amplitudes;
    const auto geometry = center_faces();
    const std::array<Field, 2> fields{{make_field(primes[0], side, geometry),
                                      make_field(primes[1], side, geometry)}};
    DeviceBuffer<Face> graph(geometry.size());
    DeviceBuffer<Field> coefficients(fields.size());
    DeviceBuffer<FourierRow> rows(static_cast<std::size_t>(count));
    check_cuda(cudaMemcpy(graph.data(), geometry.data(), geometry.size() * sizeof(Face), cudaMemcpyHostToDevice),
               "upload four-link face paths");
    check_cuda(cudaMemcpy(coefficients.data(), fields.data(), fields.size() * sizeof(Field), cudaMemcpyHostToDevice),
               "upload finite field and grounded inverse");
    const unsigned blocks = static_cast<unsigned>((count + threads - 1) / threads);
    fourier_rows<<<blocks, threads>>>(graph.data(), coefficients.data(), side, count, rows.data());
    check_cuda(cudaGetLastError(), "launch parity-star direct contraction");
    std::vector<FourierRow> out(static_cast<std::size_t>(count));
    check_cuda(cudaMemcpy(out.data(), rows.data(), out.size() * sizeof(FourierRow),
                          cudaMemcpyDeviceToHost),
               "download canonical Fourier rows");
    return out;
}

void write_row(std::ostream& output, int side, const Coordinate& k, int amplitude,
               const FourierRow& row)
{
    if (row.valid != 1) {
        throw std::runtime_error("grounded projection or coefficient norm check failed");
    }
    const bool zero_mode = std::all_of(k.begin(), k.end(), [](int value) { return value == 0; });
    if (zero_mode || amplitude == 5) {
        for (const auto& field : row.residue) {
            for (const Word residue : field) {
                if (residue != 0) {
                    throw std::runtime_error("zero momentum or pure gradient produced a nonzero row");
                }
            }
        }
    }
    if (k == Coordinate{1, 0, 0, 0} && amplitude == 1) {
        for (const auto& field : row.residue) {
            if (field[1] != 0 || field[3] == 0) {
                throw std::runtime_error("registered A/C control did not give zero A and nonzero C");
            }
        }
    }
    output << "FOURIER " << side << ' ' << k[0] << ' ' << k[1] << ' ' << k[2] << ' ' << k[3]
           << ' ' << amplitude << ' ' << primes[0] << ' ' << primes[1];
    for (int j = 0; j < sector_values; ++j) {
        output << ' ' << row.residue[0][j] << ',' << row.residue[1][j];
    }
    output << '\n';
}

void run(std::ostream& output)
{
    std::ostringstream canonical;
    std::size_t count = 0;
    for (const int side : sides) {
        const auto rows = read_side(side);
        std::size_t row = 0;
        for (int k0 = 0; k0 < side; ++k0) {
            for (int k1 = 0; k1 < side; ++k1) {
                for (int k2 = 0; k2 < side; ++k2) {
                    for (int k3 = 0; k3 < side; ++k3) {
                        for (int a = 0; a < amplitudes; ++a) {
                            write_row(canonical, side, {k0, k1, k2, k3}, a, rows[row++]);
                        }
                    }
                }
            }
        }
        count += row;
    }
    if (count != 26'112) {
        throw std::logic_error("output row count differs from registration");
    }
    output << canonical.str();
    output.flush();
    if (!output) {
        throw std::runtime_error("canonical output write failed");
    }
}

}  // namespace

int main(int argc, char**)
{
    if (argc != 1) {
        std::cerr << "usage: r480a-parity-fourier\n";
        return 2;
    }
    try {
        run(std::cout);
    } catch (const std::exception& error) {
        std::cerr << "r480a-parity-fourier: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
