# R490 independent reader provenance

This reader ports Kimi's R485 fourier_kimi.cpp from snapshot ffd5ebc8,
Git blob d0bfa78208fd1a479de2ccab7bbe26f4075a403d. Its geometry,
curl and phase stencils, backward-edge polarization, and insertion
weights retain Kimi's structure. Codex adapted those routines to
formal phases and wrote the finite-field arithmetic, whole-ring
Gaussian elimination, exact checks, and R490 output assembly.
The R490 primary implementation was not consulted.

Each scalar retains evaluation at the given Fourier roots and at their
inverses, with the corresponding external series \(1+u\) and
\(1-u+u^2\). Swapping evaluations gives the formal scalar adjoint.
The two components pivot independently over their truncated rings,
and both inverse residuals are checked through degree two. The code
checks the reversed source equation, the opposite-momentum phase
identity, trace cyclicity, and mesh inversion paired with external
reversal.

Build with a C++17 compiler.

    c++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror \
      -o fourier_jet_kimi fourier_jet_kimi.cpp

After the acquisition freeze, invoke the binary with PRIME D N for
one registered arm. Mesh \(n=8\) is optional. Standard output contains
the five canonical JET rows. The negative quadratic coefficient of
the total is reported as SOFT on standard error. The frozen source
was compiled without executing the reader.
