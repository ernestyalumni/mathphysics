# R497c primary linkwise Wilson Stein replay

The linkwise reader uses the pinned R497a geometry, native plus-Pauli
operations, Wilson and Haar directional derivatives, and audited R491
baseline. It has its own executable. R497a retains the product cutoff.

Write $b=Bx$, $g=Gb$, $s=x^Tb/2$, and $F=G\nabla f$. The
polynomial part of the link divergence is
$$
 d_e=\operatorname{div}_{x_e}F_e
 =\tfrac12\operatorname{tr}_{\mathrm{color}}
       [(GBGB-GA)_{ee}]+\tfrac12 b_e\cdot g_e.
$$
The $s\,GB$ trace term vanishes at every link because $G$ is scalar
in color and every link block of $B$ is skew in its two transverse
color indices.

The $GA$ term is assembled once from the finite plaquette list and
scalar covariance entries. In the real Walsh convention the complex
transverse block $B_{k\oplus1,k}$ is $-iM_k$, with
$M_{k\oplus1}=-M_k^T$. Thus the $GBGB$ block is
$G_k M_k^T G_{k\oplus1}M_k$ on those colors. The color trace supplies a
factor of two. Each repeated free-link type has the same Walsh-diagonal
average over the coarse cells. The sum of all constant link
contributions is checked against $-b_G$. Per frame the reader uses
the existing Walsh applications to get $g$ and $F$, sparse actions of
$A$ and $B$, and one local dot product per free link for $d_e$.

Set $V_e=\chi_e F_e$, using the registered quintic and principal
logarithm on each link. The exact Wilson derivative and Haar correction
use $V$ directly. The four terms of the Stein correction are the
Wilson and Haar derivatives, $\sum_e \chi_e d_e$, and
$\sum_e (\nabla_{x_e}\chi_e)\cdot F_e$. An exact logarithm cut-locus point
is a structural replay error under the reader's convention.

Synthetic controls run before a payload is read. They check the
R497a determinant constant and source sign, the quintic values and
scaled derivative at both thresholds and the midpoint, and equality
between the linkwise and product calculations on the common plateau.
At selected free links, a symmetric four-point stencil differentiates
the cubic direction exactly in real arithmetic and checks its
per-link divergence. A second stencil checks the weighted product
rule with one link in the shoulder and one outside its support.

## Records and build

The stdout layout is unchanged from R497a.

```text
STEIN CELL REPLICA FRAME BASE STEIN CONTROLLED
```

The private audit companion is created exclusively and uses the same
eight frames per chain as R497a.

```text
AUDIT CELL REPLICA FRAME FORCE HAAR DIV CUTOFF
DIR CELL REPLICA FRAME NATIVE_LINK CHI FX FY FZ VX VY VZ UNWEIGHTED_DIV CUTOFF
```

There is one `DIR` row per free link, in native binary order. For each
link $F$ is the uncut direction and $V=\chi_e F$. The two trailing
fields give $d_e$ and $(\nabla_{x_e}\chi_e)\cdot F_e$. The frame
`DIV` sums the products `CHI * UNWEIGHTED_DIV`. The frame
`CUTOFF` sums the linkwise cutoff derivatives. The complete
correction is the sum of the four `AUDIT` terms. A separate
stderr record `WINDOW CELL REPLICA PLATEAU SHOULDER EXTERIOR`
counts free-link occurrences across all frames in the three cutoff
regions.

Run from the worktree with a dedicated build directory. The C++17
compiler requires Boost Multiprecision headers.

```sh
mkdir -p "$R497C_BUILD"
python3 - "$R497C_BUILD" <<'PY'
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

directory = Path(sys.argv[1])
evidence = "docs/plans/yang-mills-mass-gap/ledger/evidence/"


def verified(pin, suffix, digest):
    source = subprocess.check_output(["git", "show", f"{pin}:{evidence}{suffix}"])
    if sha256(source).hexdigest() != digest:
        raise SystemExit(f"{suffix} differs from its source pin")
    return source.decode("utf-8")


source_r491 = verified(
    "1774bee29c86f3410e5ff3bf264f0d8db0c83dcb", "YM-R491/flat_fiber_quaternion.cpp",
    "a7aede961a75bf609527c1627ae352817303607340eac321114d4f1dcf0b37ce",
)
r491, _ = source_r491.split("void reduce_file(", 1)
(directory / "r491_quaternion_pinned.hpp").write_text(
    "#pragma once\n\n" + r491 + "}  // namespace\n", encoding="utf-8"
)

source_r497a = verified(
    "667c6a3cb3c954291c09948a1fc529b04b02514e", "YM-R497/fiber_stein.cpp",
    "107fd73dff2704713df6bfc2c53d555472b55c4c5f54fdd0321185978a752aad",
)
r497a, remainder = source_r497a.split("void audit_frame(", 1)
_, after_audit = remainder.split("void save_audit(", 1)
save_audit, _ = after_audit.split("void reduce_stein(", 1)
(directory / "r497a_stein_pinned.hpp").write_text(
    "#pragma once\n\n" + r497a + "void save_audit(" + save_audit + "}  // namespace\n",
    encoding="utf-8",
)
PY
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    -I "$R497C_BUILD" docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R497c/fiber_stein_linkwise.cpp \
    -o "$R497C_BUILD/r497-linkwise"
sha256sum "$R497C_BUILD/r491_quaternion_pinned.hpp" \
    "$R497C_BUILD/r497a_stein_pinned.hpp" "$R497C_BUILD/r497-linkwise"
```

After the common source and build seal, the selectors `--controls 2`
and `--controls 4` exercise the synthetic checks without raw inputs.
For the registered CPU replay, give each process a new audit path.

```sh
nice -n 10 "$R497C_BUILD/r497-linkwise" "$R497C_R491_CHAIN" "$R497C_AUDIT" \
    > "$R497C_ROWS" 2> "$R497C_LOG"
```
