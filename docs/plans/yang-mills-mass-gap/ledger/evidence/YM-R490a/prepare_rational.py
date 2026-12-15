"""Build the fixed n=2 rational jet program from its frozen stencil."""

from argparse import ArgumentParser
import hashlib
from pathlib import Path
import subprocess


PRIMARY = ("ed978a52:docs/plans/yang-mills-mass-gap/ledger/evidence/"
           "YM-R490/exact_soft_jet.cpp")
DIGEST = "ca95f5156ae538626f9d69df8ec53bda89bc1fafef08ee4188715825d9e8e3ca"


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError("Pinned modular source differs from the adapter layout")
    return source.replace(old, new)


def replace_between(source, start, end, new):
    left = source.index(start)
    right = source.index(end, left + len(start))
    return source[:left] + new + source[right:]


def adapt(source):
    source = "#include <boost/multiprecision/cpp_int.hpp>\n" + source
    source = replace_between(source, "using Word", "using Matrix",
                             "using Word = boost::multiprecision::cpp_rational;\n")
    source = replace_between(source, "constexpr std::array<Word, 3> primes",
                             "constexpr std::array<int, 2> dimensions", "")
    source = replace_once(source, "constexpr int dot_chunk = 16;\n", "")
    source = replace_between(source, "static_assert(", "using Jet", """struct Field {
    int p = 0;
    Word add(const Word& a, const Word& b) const { return a + b; }
    Word sub(const Word& a, const Word& b) const { return a - b; }
    Word signed_word(int n) const { return n; }
    Word mul(const Word& a, const Word& b) const { return a * b; }
    Word power(Word base, unsigned exponent) const {
        Word result = 1;
        for (unsigned i = 0; i < exponent; ++i) {
            result *= base;
        }
        return result;
    }
    Word inv(const Word& value) const {
        if (value == 0) {
            throw std::runtime_error("attempted rational inverse at zero");
        }
        return 1 / value;
    }
};

""")
    source = replace_between(source, "    Matrix product(const Matrix& left",
                             "    Series product(const Series& left", """    Matrix product(const Matrix& left, const Matrix& right) const
    {
        Matrix result = empty();
        for (int i = 0; i < dim_; ++i) {
            for (int k = 0; k < dim_; ++k) {
                const Word& coefficient = left[i * dim_ + k];
                if (coefficient == 0) {
                    continue;
                }
                for (int j = 0; j < dim_; ++j) {
                    const Word& other = right[k * dim_ + j];
                    if (other != 0) {
                        result[i * dim_ + j] += coefficient * other;
                    }
                }
            }
        }
        return result;
    }

""")
    source = replace_between(source, "std::vector<Word> roots(", "Momentum momentum(",
                             """std::vector<Word> roots(const Field&, int n)
{
    if (n != 2) {
        throw std::runtime_error("the rational adapter supports only n=2");
    }
    return {1, -1};
}

""")
    source = replace_once(source, "static_cast<Word>(4 - d)", "static_cast<unsigned>(4 - d)")
    if source.count("field.p - 1") != 2:
        raise ValueError("Unexpected modular negative sign conventions")
    source = source.replace("field.p - 1", "Word(-1)")
    source = replace_between(source, "bool run(std::ostream& output, bool stretch)",
                             "}  // namespace", """bool run(std::ostream& output)
{
    for (int d : dimensions) {
        if (!emit_mesh(output, Field{}, d, 2)) {
            return false;
        }
    }
    return true;
}

""")
    left = source.index("int main(")
    return source[:left] + """int main()
{
    try {
        return run(std::cout) ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << "r490-rational: " << error.what() << '\\n';
        return 1;
    }
}
"""


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    destination = parser.parse_args().output
    raw = subprocess.check_output(
        ["git", "-C", str(Path(__file__).resolve().parent), "show", PRIMARY])
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Unexpected modular source digest")
    destination.write_text(adapt(raw.decode()))


if __name__ == "__main__":
    main()
