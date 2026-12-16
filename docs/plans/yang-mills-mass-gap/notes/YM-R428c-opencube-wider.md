# YM-R428c L2a. Signed one-hop exits on a trivalent SU(2) cube

## Result and correction

[The degree-36 construction](../ledger/evidence/YM-R428c/widecube/design.md)
at `843209f8`, `c1add47e` produced **798,849**
states and **26,850,708** directed moves. The RTX 3060
and RTX 3070 ran the same CUDA calculation. The ARM64
Mac used the independent polynomial calculation from
[K5c1](YM-R428c-opencube-tensor.md) with larger ranges.
All three files agree byte for byte. Reducing to degree
24 reproduces the earlier 30,388 states and 687,912
moves byte for byte after index remapping.

**The prediction of both signs among the exits failed.**
All 8,011,152 negative moves preserve degree. The original
verifier stopped at its first `mixed exits` test.
[An amended control](../ledger/evidence/YM-R428c/widecube/sign-control.md)
at `90b6e558` registered an explanation before examining
the individual crossing counts. The new check used the same
files. Every move passed its predicted sign. This is a
sign convention on a trivalent open cube. Signed paths
can traverse negative moves before exiting.

| Interior R | Interior states | Exits | Distinct targets | R−2 to R+2 | R to R+2 | R to R+4 |
|---:|---:|---:|---:|---:|---:|---:|
|24|30,388|288,816|67,548|47,664|155,496|85,656|
|28|99,784|941,880|191,215|152,496|525,504|263,880|
|32|294,741|2,738,598|493,414|442,056|1,568,856|727,686|

For a face let a and b count raised parallel links on
its two axes. Only an A raise and a B lowering give a
negative corner. Each A link meets both B links. Thus
the sign is \((-1)^{a(2-b)}=(-1)^{ab}\), and degree
changes by \(2(a+b)-4\). A nonzero change implies
positive sign. The proof works at any link label on
this graph. The table counts all moves in the degree-36
graph by the two numbers of raises. Switching the axes
leaves the rule unchanged.

| a \ b | 0 | 1 | 2 |
|---:|---:|---:|---:|
|0|1,768,446|3,110,616|1,430,100|
|1|3,110,616|8,011,152|3,110,616|
|2|1,430,100|3,110,616|1,768,446|

### Size and integer controls

The closed-strand bound in K5c1 gives \(4j_e\le n\),
so every twice-spin label fits in 0 through 9 and the
twelve nibbles fit in 48 bits. The CUDA enumeration uses
\(10^8\) prefixes. Admission of the four transverse links
checks the two pairs of triangle ranges at their endpoints.
With \(h=(A+B+C)/2\le13\), a corner is bounded in
absolute value by \(10\cdot15\), and each denominator
factor by 10. Both \(150^4=506250000\) and \(10^4\)
fit signed 32 bits. Counts of records and faces per
row stay below the tested limits. Each GPU row batch
has at most \(32768\cdot96\cdot16=48\) MiB.

In the polynomial calculation the sum of absolute
coefficients before collecting monomials is at most
\(2^{13}\) by the binomial theorem. The two slot
operations multiply this by at most \(2\cdot9^2\).
The squared Fock sum is bounded by
\(1000\cdot 2^{26}(9!)^3\) and each computed norm is
also checked against its factorial formula. The nonzero
integer quotient is bounded by \(2^{13}\cdot162\)
before its tighter check against 150. Multiplying the
Fock bound by 150, or constructing factorials through
23, is within signed 128 bits. All polynomial identities,
norms and adjoint tests passed. Every signed fraction
in the output was checked for reduction and the stated
range. The file contains exactly 436,002,128 bytes,
using an eight-byte count, eight bytes per word and
sixteen bytes per move.

This only supplies \((1-P_R)AP_R\) for
\(A=S/12\). The one-hop action from the interior is
complete since no move increases degree by more than
four. A return error for the exponential still requires
the sizes of the exiting amplitudes and an estimate of
all possible middle paths. No spectral bound is being
inferred here.

## Replay

Use SRC for the absolute `ledger/evidence/YM-R428c/widecube`
directory, and GRAPH for the original K5c1 binary.
Use fresh scratch and claim each host. Rebuild the GPU
executable on each Linux host. Transfer the three outputs
back for comparison. The original verifier must fail at
`mixed exits` after completing the first extraction.
The second validates the new control. All claims ended.

```sh
nvcc --std=c++17 -O3 -arch=sm_86 -I "$SRC/../opencube" "$SRC/graph.cu" -o graph
./graph desktop.bin 'RTX 3060' >desktop.log
./graph laptop.bin 'RTX 3070' >laptop.log
clang++ -std=c++17 -O3 "$SRC/independent.cpp" -o spinors
./spinors mac.bin >mac.log
for h in laptop mac; do cmp desktop.bin "$h.bin"; cmp desktop.log "$h.log"; done
g++ -std=c++17 -O3 "$SRC/verify.cpp" -o verify
if ./verify desktop.bin legacy.bin >checks.log 2>error.log; then exit 1; fi
grep -Fx 'failed mixed exits' error.log
g++ -std=c++17 -O3 "$SRC/verify_sign.cpp" -o verify_sign
./verify_sign desktop.bin recheck.bin >sign.log
cmp legacy.bin recheck.bin
cmp legacy.bin "$GRAPH"
sha256sum -c "$SRC/results.sha256"
```
