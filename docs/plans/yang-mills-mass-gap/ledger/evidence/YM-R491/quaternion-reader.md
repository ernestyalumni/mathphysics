# R491 primary quaternion reducer

The reader follows registration b10ed651. Its scalar-first negative-cross
product follows the plus-Pauli convention in
Rust/lattice-gauge/src/su2.rs and Rust/lattice-gauge/cuda/su2_update.cu.
It independently assembles the R483 first-parity stencil, solves the
representative-cell harmonic equation over the rationals, and checks
the full-lattice residual and classical norm exactly.

Build with C++17 and the header-only Boost.Multiprecision library.

    c++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror \
      -o flat_fiber_quaternion flat_fiber_quaternion.cpp

Run with a single sealed raw frame file as its argument. The first frame
key is zero. Scores are beta times the first action derivative divided
by the square root of the coarse-cell count. Tangents are beta times
the second action derivative per coarse cell minus the registered
classical stiffness inside that factor. The correction is tangent
minus the squared score.

The reader checks the exact header and payload size, every fixed link
against the identity, and every quaternion against the \(10^{-8}\) norm
tolerance. It does not renormalize the input. Beta-zero score, tangent,
and correction are required to be exactly zero. The source was compiled
before measurement. No frames were opened for the freeze.
