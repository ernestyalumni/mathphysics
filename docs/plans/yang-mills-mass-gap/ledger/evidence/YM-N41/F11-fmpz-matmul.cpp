// Pure exact matrix multiplication for the separable F11 root transform.
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <iostream>
#include <string>

namespace {
class Matrix {
public:
    Matrix(slong rows, slong cols) { fmpz_mat_init(value, rows, cols); }
    ~Matrix() { fmpz_mat_clear(value); }
    Matrix(const Matrix&) = delete;
    Matrix& operator=(const Matrix&) = delete;
    fmpz_mat_t value;
};

bool read_matrix(Matrix& matrix) {
    std::string integer;
    for (slong i = 0; i < fmpz_mat_nrows(matrix.value); ++i) {
        for (slong j = 0; j < fmpz_mat_ncols(matrix.value); ++j) {
            if (!(std::cin >> integer) ||
                fmpz_set_str(fmpz_mat_entry(matrix.value, i, j), integer.c_str(), 10) != 0) {
                return false;
            }
        }
    }
    return true;
}

void write_matrix(const Matrix& matrix) {
    for (slong i = 0; i < fmpz_mat_nrows(matrix.value); ++i) {
        for (slong j = 0; j < fmpz_mat_ncols(matrix.value); ++j) {
            char* integer = fmpz_get_str(nullptr, 10, fmpz_mat_entry(matrix.value, i, j));
            std::cout << integer << '\n';
            flint_free(integer);
        }
    }
}
}  // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    flint_set_num_threads(1);
    slong m, k, n;
    if (!(std::cin >> m >> k >> n) ||
        m <= 0 || k <= 0 || n <= 0 || m != k ||
        m > 165 || n > 7425 || k*n > 66825 || m*n > 66825) {
        std::cerr << "Invalid bounded transform dimensions\n";
        return 2;
    }
    Matrix left(m, k), right(k, n), result(m, n);
    if (!read_matrix(left) || !read_matrix(right)) {
        std::cerr << "Invalid matrix input\n";
        return 3;
    }
    std::string extra;
    if (std::cin >> extra) {
        std::cerr << "Trailing matrix input\n";
        return 4;
    }
    fmpz_mat_mul(result.value, left.value, right.value);
    write_matrix(result);
    return std::cout ? 0 : 5;
}
