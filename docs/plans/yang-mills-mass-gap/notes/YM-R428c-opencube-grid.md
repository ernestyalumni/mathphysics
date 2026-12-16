# YM-R428c L4a. A Wilson grid with unchanged exterior evolution

The 27 spatial arguments of the [registration](../ledger/evidence/YM-R428c/grid/design.md)
use the [R=32 evolution](YM-R428c-opencube-onehop.md).
Only the observed starts and rows change. The
R=32 matrix and the departure map through degree 36
are untouched. Observing just degree at most 16
requires 89 starting orbits and 1922 rows in the
physical spin basis. The absolute rounding constants
at R=32 remain valid because restriction is a contraction.
Each Poisson sum is a separate observation of the same
powers. The number of arguments does not multiply an
individual error budget.

The two grid writers gave the same 145103844 bytes.
The first uses exact rational successive Poisson
terms. The Kimi K3.1 Pro via Pi reconstruction uses
the common denominator 201! times the 201st power
of the denominator of the rational rate and integer
quotients. Every old weight matched. The reference
orbits also match after reindexing to the earlier
degree-24 graph.

The two RTX cards and the independently programmed
ARM64 CPU reader agreed on all 1253328 bytes of the
pilot and all **37182064** bytes in the full output.
All 1710580 prior coordinates and 7298 prior exit
pairs including the initial zeros matched. Every
one of 394 required locality zeros and 282 nonidentity
stabilizer checks passed. The largest observed
transpose mismatch was two grid units, below the
registered prediction of 20 and the absolute ceiling
of 80000. All starts gave a nonzero exit by step 81.
These tests certify agreement of the discrete
calculations. They have no eigenvalue verdict.

## Reproduction

Design e402182b, programs 79567ebf. Use SRC for
`ledger/evidence/YM-R428c/grid`, PAST for the
L2b R=32 directory, OLD for the L1a directory.
Use absolute paths, registered claims and separate
scratch on each host. Compile the CUDA program
with nvcc and the unchanged L2b CPU program with
the ARM64 clang++ compiler. Copy the appropriate
input and return the output after each step. The
commands below show the stages in order.

```sh
python3 -I -B "$SRC/restrict.py" "$PAST" >prepare.log
python3 -I -B "$SRC/reconstruct.py" "$PAST/alternate.bin" "$PAST/other_orbits.txt" alternate.bin
python3 -I -B "$SRC/check_grid.py" "$OLD" "$PAST" inputs >inputs.log
nvcc --std=c++17 -O3 -arch=sm_86 -I "$SRC/../opencube" "$SRC/evolve.cu" -o evolve
clang++ -std=c++17 -O3 "$SRC/../onehop/reader.cpp" -o reader
for stage in pilot full; do
    if test "$stage" = pilot; then n=3; suffix=-pilot; else n=0; suffix=; fi
    ./evolve input.bin "desktop$suffix.bin" "$n" "RTX 3060"
    ./evolve input.bin "laptop$suffix.bin" "$n" "RTX 3070"
    ./reader alternate.bin "mac$suffix.bin" "$n"
    python3 -I -B "$SRC/check_grid.py" "$OLD" "$PAST" "$stage" >"$stage.log"
done
sha256sum -c "$SRC/results.sha256"
```

Full runs took about 2.6 and 2.4 seconds on the two
RTX devices, and about 70 seconds on the CPU.
These timings exclude compilation and transport.
