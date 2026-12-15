# R490 exact Taylor jets for the Wilson fiber response

The primary reader constructs the four oriented fine links of each
plaquette on the rooted factor-two forest. Its free curl square
includes the internal momentum roots and the degree-two Taylor
coefficients of the shifted axis-zero phase. It solves the external
harmonic continuation in the same field and checks the full free
curl residual.

The constant inverse is computed by modular row elimination.
The first and second coefficients use the inverse recurrence, and
every coefficient of the inverse residual is checked. Matrix
products use bounded blocks of sixteen 64-bit products before each
modular reduction.

The formal adjoint reverses the internal roots and substitutes
`u -> -u + u^2` before transposing. In coefficients, that substitution
maps `(a0,a1,a2)` to `(a0,-a1,a1+a2)`. The reader independently
constructs the negative pulse at the shifted momentum and verifies
that its negative equals the adjoint at every entry. It also checks
cyclic changes of the starting edge on every plaquette and compares
two cyclic regroupings of the phase trace at the first and last
internal momenta. The classical term is the squared curl of the
harmonic continuation per coarse cell. Each determinant piece uses
the registered Brillouin mesh average.

Standard output consists of canonical `JET` rows with the constant,
linear, and quadratic coefficients in each field. The `SOFT` lines
on standard error record the negative quadratic coefficient of the
total in each field. The reader checks the classical coefficients,
the even total, and the two-dimensional disk result. The
four-dimensional constant is retained on the finite mesh.

## Build and replay

Build from the frozen worktree into a dedicated directory on the
mounted data drive. The primary uses ordinary C++17 on a CPU.

```sh
c++ -std=c++17 -O3 -Wall -Wextra -Werror -pedantic \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R490/exact_soft_jet.cpp \
    -o "$R490_BUILD/r490-exact-jet"
sha256sum "$R490_BUILD/r490-exact-jet"
```

After the source and binary freezes and the registered CPU claim,
run the core packet with `n=2,4`.

```sh
nice -n 10 "$R490_BUILD/r490-exact-jet" core > "$R490_ROWS" 2> "$R490_LOG"
```

The core packet contains 60 rows. The `stretch` selector uses the
same exact reader for `n=8` and emits 30 rows. The registration
releases that packet after the core comparison passes.
