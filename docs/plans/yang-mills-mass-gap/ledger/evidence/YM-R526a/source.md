# R526a source and reconciliation receipt

The CUDA producer reuses R496's folded momentum table, planar current
numerator, reflection multiplicities, compensated device summation,
and explicit zero momentum control. The inherited R496 source
has SHA-256
`c06712cb63f10194f2bcdb1aa2d98e79913822d63429356c9709ad2f4b21c29f`.
The new transverse entries contain the five digit-character
products evaluated in long double and rounded on upload. The device
reduces the five columns together. At each positive index the two
single-digit terms are combined as
\((1-2p)^2+4p(1-p)\cos^2(\pi m2^j/N)\), with the discrete
cosine zeros represented exactly. The folded uniform-axis
characteristic is checked against the normalized finite-window entry
before launch. Both producers check Parseval independently.
At \(L=64\) there are 16,641 planar and transverse entries.
The three principal device arrays and the zero witness total
1,730,704 bytes with their declared struct layouts.

The CPU source constructs individual digit probabilities and directly
transforms all \(N\) momenta. It uses the positive heat mixture and
geometrically sized time intervals of the design. Its error bounds
are for the omitted integral and exact-arithmetic quadrature.
The finite numerical comparison checks quadrature convergence and
FP agreement. The reduced values are finite Maxwell controls at
the specified lattice spacings.

## Build and staged execution

Build the CUDA and C++17 heat reader from the same source freeze.
The two CUDA builds target the RTX SM 8.6 architecture with FMA
disabled. Build locations, binary checksums, and the optional
third-family pilot are captured in the run seal.

```sh
R526A_PACKET=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R526a
nvcc -std=c++17 -O3 -arch=sm_86 --fmad=false -Xcompiler=-Wall,-Wextra,-Werror \
    "$R526A_PACKET/dyadic_maxwell.cu" -o "$R526A_BUILD/r526a-dyadic-gpu"
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    "$R526A_PACKET/dyadic_heat.cpp" -o "$R526A_BUILD/r526a-dyadic-heat"
sha256sum "$R526A_PACKET/"{dyadic_maxwell.cu,dyadic_heat.cpp,compare_dyadic.py} \
    "$R526A_BUILD/"{r526a-dyadic-gpu,r526a-dyadic-heat}
```

Run the same stage on both GPUs. On the desktop, select the
registered RTX explicitly through CUDA visibility. Run the
heat reader on one niced CPU. Use `pilot`, then `core`, then
`held` once the preceding numerical gate has passed.

```sh
"$R526A_BUILD/r526a-dyadic-gpu" "$R526A_STAGE" > "$R526A_GPU_ROWS"
nice -n 10 "$R526A_BUILD/r526a-dyadic-heat" "$R526A_STAGE" > "$R526A_HEAT_ROWS"
python3 "$R526A_PACKET/compare_dyadic.py" stage "$R526A_STAGE" \
    "$R526A_DESKTOP_ROWS" "$R526A_LAPTOP_ROWS" "$R526A_HEAT_ROWS"
python3 "$R526A_PACKET/compare_dyadic.py" growth \
    "$R526A_DESKTOP_PILOT" "$R526A_DESKTOP_CORE" "$R526A_DESKTOP_HELD"
```

The optional reconciler switch `--direct FILE` uses the
independently frozen pilot records with schema
`DIRECT L N LAW V`, in the same order as the two producers.
The same endpoint and CPU-agreement limits apply to these records.
The growth command applies the preregistered finite-size forecasts
separately from the platform and arithmetic gates.

## Additional L128 holdout

The separately registered extension adds the selector `stretch`.
It evaluates (L=128) with the same CUDA kernel. The heat
reader uses orders 20 and 24 in that stage and emits
`HEAT20 L N LAW V20 V24 BOUND20 BOUND24`. The inputs to
earlier stages and their output formats are unchanged.
Use the RTX's CUDA UUID when the host's PCI and CUDA enumeration
orders differ. The held-out reconciliation reads the prior core and
held outputs together with the three new streams.

```sh
"$R526A_BUILD/r526a-dyadic-gpu" stretch > "$R526A_GPU_STRETCH_ROWS"
nice -n 10 "$R526A_BUILD/r526a-dyadic-heat" stretch > "$R526A_HEAT_STRETCH_ROWS"
python3 -B "$R526A_PACKET/check_stretch.py"     "$R526A_DESKTOP_STRETCH" "$R526A_LAPTOP_STRETCH" "$R526A_HEAT_STRETCH_ROWS"     "$R526A_DESKTOP_CORE" "$R526A_DESKTOP_HELD"
```
