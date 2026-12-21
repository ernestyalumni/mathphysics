// Exact sparse paired Bernstein midpoint matrices, binary magnitude protocol.
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <gmp.h>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>

namespace {
bool read_u32(uint32_t& value) {
    unsigned char b[4];
    if (!std::cin.read(reinterpret_cast<char*>(b), 4)) return false;
    value = uint32_t(b[0]) | (uint32_t(b[1]) << 8) |
            (uint32_t(b[2]) << 16) | (uint32_t(b[3]) << 24);
    return true;
}
struct Matrix {
    fmpz_mat_t value;
    Matrix(slong r, slong c) {fmpz_mat_init(value,r,c);}
    ~Matrix() {fmpz_mat_clear(value);}
    Matrix(const Matrix&) = delete;
    Matrix& operator=(const Matrix&) = delete;
};
}
int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    flint_set_num_threads(1);
    uint32_t width,other,bytes;
    if (!read_u32(width) || !read_u32(other) || !read_u32(bytes) ||
        !(width==9 || width==45 || width==165) || other!=66825/width ||
        bytes<1 || uint64_t(bytes+2)*2*66825 > 128*1024*1024ULL) {
        std::cerr << "invalid bounded split header\n"; return 2;
    }
    // Each row of the paired nonnegative scaled transform sums to 2^8.
    std::vector<std::vector<std::pair<slong,ulong>>> sparse(2*width);
    for (uint32_t i=0; i<2*width; ++i) {
        uint32_t sum=0;
        for (uint32_t j=0; j<width; ++j) {
            uint32_t value;
            if (!read_u32(value) || value>256 || sum+value>256) {
                std::cerr << "invalid split matrix\n"; return 3;
            }
            if (value) sparse[i].emplace_back(j,value);
            sum+=value;
        }
        if (sum!=256) {std::cerr<<"invalid row sum\n";return 4;}
    }
    Matrix input(width,other), output(2*width,other);
    std::vector<unsigned char> buffer(bytes+1);
    mpz_t z;
    mpz_init(z);
    for (slong i=0; i<slong(width); ++i) {
        for (slong j=0; j<slong(other); ++j) {
            int sign=std::cin.get();
            if ((sign!=0 && sign!=1) ||
                !std::cin.read(reinterpret_cast<char*>(buffer.data()),bytes)) {
                std::cerr<<"invalid input magnitude\n";mpz_clear(z);return 5;
            }
            mpz_import(z,bytes,-1,1,0,0,buffer.data());
            if (sign) mpz_neg(z,z);
            fmpz_set_mpz(fmpz_mat_entry(input.value,i,j),z);
        }
    }
    if (std::cin.get()!=EOF) {std::cerr<<"trailing bytes\n";mpz_clear(z);return 6;}
    for (slong i=0; i<slong(2*width); ++i) {
        for (const auto& term:sparse[i]) {
            for (slong j=0; j<slong(other); ++j) {
                fmpz_addmul_ui(fmpz_mat_entry(output.value,i,j),
                               fmpz_mat_entry(input.value,term.first,j),term.second);
            }
        }
    }
    for (slong i=0; i<slong(2*width); ++i) {
        for (slong j=0; j<slong(other); ++j) {
            fmpz_get_mpz(z,fmpz_mat_entry(output.value,i,j));
            std::cout.put(mpz_sgn(z)<0 ? 1 : 0);
            mpz_abs(z,z);
            std::fill(buffer.begin(),buffer.end(),0);
            size_t count=0;
            if (mpz_sizeinbase(z,2)>8ULL*(bytes+1)) {
                std::cerr<<"output magnitude exceeds bound\n";mpz_clear(z);return 7;
            }
            mpz_export(buffer.data(),&count,-1,1,0,0,z);
            std::cout.write(reinterpret_cast<const char*>(buffer.data()),bytes+1);
        }
    }
    mpz_clear(z);
    return std::cout ? 0:8;
}
