# R481a direct CUDA fourth response

The CUDA kernel mirrors the polar Gauss–Legendre nodes and accumulates
16 positive pair integrals, including the pair mass. With axial
projection `r*x`, the mirrored odd factor is `-expm1(-2*h*r*x)`
and the even factor is two minus that value. This preserves the small
odd moments when the two polar exponentials are close.

The host divides by the shifted pair mass and forms the five conditional
marked moments from the angular identities in R481 equation (4). It
integrates those moments against the registered shifted Gaussian radius
and the pair mass to power d. The final signed combinations for the
variance, covariance, and fourth cumulant use long double and the
coefficients from equation (2). The producer emits 32 `Q4 d beta order
value` rows, in dimension, coupling, and order sequence.

The generated header reuses the Gauss–Legendre rules, angular and radial
maps, and CUDA buffer helper from R479a. The extraction checks the
digest of that source before copying the named sections. Peak explicit
device allocation at order 192 is 34,560 bytes. Each one-radius block
uses 32 KiB of shared memory.

## Generate the common quadrature header

From the frozen worktree use a dedicated build directory on the
mounted data drive. The earlier source pin must be available in the
local Git object store. The generated header can be copied byte for
byte for a second device build.

```sh
mkdir -p "$R481_BUILD"
python3 - "$R481_BUILD" <<'PY'
import hashlib
from pathlib import Path
import subprocess
import sys

pin = (
    "caab92bbd1f47ad68a303e6cace5e7d6cce0cd25:"
    "docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R479a/center_quadrature.cu"
)
raw = subprocess.check_output(["git", "show", pin])
expected = "65743d553babe6f3d3db00ae9cfc767295894e0377304cd1f2612961cca7ec07"
if hashlib.sha256(raw).hexdigest() != expected:
    raise SystemExit("R479a quadrature source differs from its pin")
includes, body = raw.decode("utf-8").split("\nnamespace {\n", 1)

def between(start, end):
    left = body.index(start)
    return body[left:body.index(end, left + len(start))]

grid = between("constexpr long double pi =", "struct PairMoments {")
grid = grid.replace("constexpr std::array<char, 3> channels{{'A', 'B', 'C'}};\n", "")
utilities = between("std::vector<RadialPoint> radial_rule(", "__device__ void add(")
header = (
    "#pragma once\n\n" + includes
    + "\nnamespace r479_grid {\n\n"
    + grid + utilities + "}  // namespace r479_grid\n"
)
(Path(sys.argv[1]) / "r479_angular_grid.cuh").write_text(header, encoding="utf-8")
PY
```

## Build and replay

```sh
nvcc -std=c++17 -O3 -arch=sm_86 --fmad=false -I "$R481_BUILD" \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R481a/fourth_quadrature.cu \
    -o "$R481_BUILD/r481a-fourth-quadrature"
sha256sum "$R481_BUILD/r479_angular_grid.cuh" "$R481_BUILD/r481a-fourth-quadrature"
```

With the registered reader pins, deployed binary digests, and hardware
claim in place, capture one direct stream.

```sh
timeout 480 "$R481_BUILD/r481a-fourth-quadrature" > "$R481_Q4_ROWS" 2> "$R481_Q4_LOG"
```
