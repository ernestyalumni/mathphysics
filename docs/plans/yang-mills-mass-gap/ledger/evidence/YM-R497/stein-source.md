# R497a primary Wilson Stein replay

The primary reuses the hash-pinned R491 quaternion reader at
`1774bee2` for the forest, exact harmonic continuation, native
quaternion operations, raw decoder, and baseline estimator.
The scalar covariance uses real Walsh blocks on the side-two
coarse cells. Each block has a checked positive Cholesky
factorization and inverse residual. The applied covariance uses
the corresponding Walsh transform and inverse transform.

For native plus-Pauli components represented as $x+i y$, the
transverse first derivative of the centered Hessian is $-iM$.
Thus for an oriented pair $j<k$, its real $jx,ky$ entry is
$+M_{jk}$ and its $jy,kx$ entry is $-M_{jk}$, with the
registered coarse-volume scaling in $B$. A two-link synthetic
logarithm compares that sign and normalization against the
inherited right-insertion action derivative. The controls also
check the Gaussian determinant constant and the pointwise Stein
identity at zero and on fixed sparse and dense coordinates.
The file reader runs these controls before reading the frame
payload.

The reanalysis reconstructs the principal free-link logarithms
without changing the R491 baseline fields. It applies the Wilson
directional derivative to each full plaquette product and uses the
spherical Haar density derivative in the same logarithm coordinates.
The cutoff is the registered product of quintic factors with the
scaled-coordinate chain derivative. For ordinary frames outside
its support the Stein term is exactly zero. Audited frames retain
their unweighted force terms at interior chart points.

## Audit records

The canonical output uses `STEIN CELL REPLICA FRAME BASE STEIN CONTROLLED`.
The separate private audit companion records

```text
AUDIT CELL REPLICA FRAME CHI FORCE HAAR DIV CUTOFF
DIR CELL REPLICA FRAME NATIVE_LINK VX VY VZ
```

One `DIR` row follows for each free link in native binary order.
Its three components give the uncut direction $v=G\nabla f$ in
scalar-first plus-Pauli vector coordinates.
`FORCE` is $-\sqrt\beta\,dH_0(y)[v]$.
`HAAR` is $\beta^{-1/2}\,d\log J(y)[v]$ with the product Haar
Jacobian understood.
`DIV` is the divergence of $v$ in scaled coordinates, and
`CUTOFF` is $\nabla_x\chi\cdot v$.
The Stein term is `CHI*(FORCE+HAAR+DIV)+CUTOFF`.
The audit file uses an exclusive create.

## Build

Generate the verified header and build in a dedicated external-drive
directory. Boost Multiprecision headers are required.

```sh
mkdir -p "$R497_BUILD"
python3 - "$R497_BUILD" <<'PY'
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

pin = (
    "1774bee29c86f3410e5ff3bf264f0d8db0c83dcb:"
    "docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R491/flat_fiber_quaternion.cpp"
)
source = subprocess.check_output(["git", "show", pin])
if sha256(source).hexdigest() != "a7aede961a75bf609527c1627ae352817303607340eac321114d4f1dcf0b37ce":
    raise SystemExit("R491 quaternion source differs from its pin")
prefix, _ = source.decode("utf-8").split("void reduce_file(", 1)
header = "#pragma once\n\n" + prefix + "}  // namespace\n"
(Path(sys.argv[1]) / "r491_quaternion_pinned.hpp").write_text(header, encoding="utf-8")
PY
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    -I "$R497_BUILD" docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R497/fiber_stein.cpp \
    -o "$R497_BUILD/r497-stein"
sha256sum "$R497_BUILD/r491_quaternion_pinned.hpp" "$R497_BUILD/r497-stein"
```

At the registered source, build, and comparison freeze, the
`--controls 2` and `--controls 4` selectors run the synthetic
checks without a raw chain. After the separate audit and CPU
claim, give each replay its own private audit file.

```sh
nice -n 10 "$R497_BUILD/r497-stein" "$R497_R491_CHAIN" "$R497_AUDIT" \
    > "$R497_ROWS" 2> "$R497_LOG"
```
