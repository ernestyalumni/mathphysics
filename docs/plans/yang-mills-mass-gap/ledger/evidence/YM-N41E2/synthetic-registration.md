# N41E2 synthetic six-moment consumer registration

**Predictions and design frozen before execution.** This is a validation of the resident axis sequence and bilinear dot in axis_moments.cu, based on the V0 modular primitive. It uses manufactured rational arrays only. It has no physical H coefficients, no inferred row sign, and no continuum claim. E1 owns generation and common-color projection. An independent source must be frozen before the primary consumer runs.

## 1. Fixtures

All indices start at zero. Write \(i=\sqrt{-1}\) and \(r_m(x)=(x\bmod m)-\lfloor m/2\rfloor\), with nonnegative remainder. Use row-major storage and the axis order in interface.md. There are three fixtures in order "toy", "toy-zero-G", "cap2". The two toy fixtures have \(y=2,g=3,P=2\); cap2 has \(y=14,g=285,P=216\). The last P is the upper envelope on the compact axis, not a claimed physical projection dimension.

For both toy fixtures let \(u=(((a y+b)y+c)g+d)\) be the flat H index, and \(v=\nu g+d\) the flat PH index. Set

\[
H[a,b,c,d] = \tfrac13(r_7(5u+1)+i r_5(3u+4)),
\quad
PH[\nu,d] = \tfrac13(r_5(4v+3)+i r_5(3v+2)).
\]

For cap2 set

\[
f_{t,d}(j) = \tfrac13\left(
 r_5(j(2d+3)+t+2d+1)+i r_5(j(d+2)+3t+d+1)\right),
\]

where \(t=0,1\) and \(d=0,1,2,3\) is an axis number, not a basis label. Use

\[
H[j_0,j_1,j_2,j_3]=
     \sum_{t=0}^1\prod_{d=0}^3 f_{t,d}(j_d).
\]
The independent compact test tensor is
\[
g_{t,d}(j)=\tfrac13\left(
 r_5(j(d+4)+2t+d+2)+i r_5(j(2d+1)+t+3d+4)\right),
\quad PH[j_0,j_1]=\sum_{t=0}^1\prod_{d=0}^1g_{t,d}(j_d).
\]
Both compact tensors are independent manufactured inputs, not projections of the corresponding H.

For a square map with seed \(s\) and size \(n\), define \(a=\min(i_0,j_0)\), \(b=\max(i_0,j_0)\) for row \(i_0\), column \(j_0\). The following is the matrix entry, in both toy and cap2 fixtures:

\[
A_s[i_0,j_0]=
 \tfrac15\left(r_5(2a+3b+s)+i r_5(3a+4b+2s+1)\right)
\]
when \(|i_0-j_0|\le 1\), and zero otherwise. For G on cap2 (seed 2), additionally set the entire middle row and column, number 142, to zero. For toy-zero-G replace every entry of G by zero (the null column and value pointer case). The seeds are 1 for Wy, 2 for G, 3 for W0. Their dimensions are \(y,g,P\), respectively. The one-row mean maps of seed \(s\), length \(n\), have entry
\[
m_s[j]=\tfrac15\left(r_5(3j+s)+i r_5(4j+2s)\right).
\]
Use seed 4 (length y) for my and seed 5 (length g) for mg. Canonical CSR omits exact complex-zero entries, preserves increasing columns, and allows empty rows, including an entirely empty map.

The mathematical oracle uses the six expressions in interface.md Section 2, including ordinary transposes. The toy oracle is direct enumeration of the finite sums over all indices of the two manufactured tensors. For cap2, use the separable rank-two formula. For example, its V is the sum over \(t,t'=0,1\) of \(\prod_{d=0}^2[f_{t,d}^{T}W_y f_{t',d}][f_{t,3}^{T}Gf_{t',3}]\). The other five use the same factorization of each appropriate axis, replacing a Gram by the product of two mean contractions when the two copies are integrated independently, and using g rather than f for U0,V0. This independent calculation need not materialize the large tensors.

## 2. Exact residues and CRT

For each valid fixture use primes in the order 2147483647, 2147483629, 2147483587. Verify primality, distinctness and the clearing condition at runtime before invoking CUDA. The common integer clearing is \(D=3^8 5^7\): all H real/imaginary denominators divide \(3^4\), PH denominators divide \(3^2\), and all five maps have denominators dividing five. It follows from interface.md Section 4 that every moment's real and imaginary denominator divides D.

For the scaled signed integer components a conservative bound is \(B=10^{25}\) in all three fixtures. Indeed \(L(H)<6{,}000{,}000\) since an H entry's component sum is at most \(2(4/3)^4<7\) and there are 782,040 entries in the largest H. The analogous \(L(PH)<250{,}000\) follows from the two-factor formula with at most 61,560 entries. The toys are smaller even under the larger per-entry bounds. Each square map's component column-sum is at most \(12/5<3\), and means have maximum component sum \(4/5<1\). Thus every component of a raw scalar is bounded in absolute value by \((6{,}000{,}000)^2 3^4\), and multiplying by \(D<6\cdot10^8\) gives less than B. The three prime product exceeds \(2B\). This certifies signed CRT of D times every raw component, even if cancellation is severe. The primary outputs both unscaled modular residues and signed scaled-integer CRT components.

## 3. Negative controls

After the three valid fixtures, use the unmodified toy at the first prime as the starting input of each of the following ten malformed calls. Restore the original inputs after each independent call. Status two is required, and the six output slots initialized to (123,456) must remain unchanged.

| Name | Mutation |
|---|---|
| bad-prime | Set p to 2147483646. |
| zero-y | Set y to zero. |
| null-map | Set the Wy descriptor pointer null. |
| short-cap | Set explicit device allocation cap to one byte less than the exact consumer bound for the toy. |
| bad-shape | Set the Wy descriptor source to y+1. |
| bad-offset | Increase the last Wy row offset by one. |
| bad-column | Set the first Wy column to y. |
| duplicate-column | Duplicate the first Wy column in the second position of its first row. |
| descending-column | Exchange the first two Wy column indices without moving the entries. |
| bad-residue | Set the first H real residue to p. |

The invalid calls must be rejected by host-side validation before allocating device buffers. There are no arbitrary invalid pointer addresses. Inputs are ordinary host arrays retained for the duration of the call. The consumer is only defined for host pointers and does not dereference caller-provided CUDA virtual addresses.

## 4. Outputs, resource cap, decision

Canonical CSV header is

    kind,fixture,p,status,index,re,im

For each valid fixture in order, output kind "residue", prime in registered order, status zero, six index labels M,Z,U,V,U0,V0 in order, and complex residue components as unsigned decimal. Then output six rows of kind "crt", p=0, status zero, the same labels and signed integer components recovered after multiplying by D. Integers are plain decimal without leading zeros, except zero itself. Invalid rows follow the listed order, kind "invalid", fixture the mutation name, the prime actually supplied, status two, index "-", and the two final fields empty. A valid nonzero status, malformed-call status different from two, altered invalid-call sentinels, or failed primality/clearing check is an unresolved run. Residue and CRT output must match the independent reader exactly, including all 54 valid modular rows and 18 CRT rows. There are 10 invalid rows, for 82 data rows in all. Preserve primary and independent stdout/stderr and exit status before comparison. A failed run is preserved; any recovery requires a prospective amended registration.

Compile once on one niced desktop CPU with nvcc C++17, shared PIC, optimization O2 and sm_86 target. The commands in the evidence directory after the two source freezes are

    timeout 180s nice -n 19 nvcc --std=c++17 -O2 -arch=sm_86 -shared -Xcompiler=-fPIC axis_moments.cu -o "$BUILD/libn41e2.so"
    timeout 180s nice -n 19 python3 -B validate_axis_moments.py "$BUILD/libn41e2.so" "$SCRATCH/axis-primary.csv"

There is one bounded primary invocation, desktop RTX 3060 only, cap 180s, 512 MiB explicit device allocation, host RSS target below 512 MiB and monitored, no laptop GPU. The CUDA context may reserve larger host virtual address ranges, so do not impose an address-space cap on the CUDA/driver process. In this series the cap-two explicit allocation is smaller than 20,829,608 bytes by the interface's dense-map bound, and only one fixture/prime is resident at once. Record elapsed time, RSS and resource samples. A fresh ym-mon sample and recorded claim/release are required before/after acquisition, with PI dispatch. No run yet.

A successful comparison validates the new resident axis sequence, transpose convention, sparse map packing, deterministic dot reductions across multiple blocks, and CRT reconstruction on these synthetic inputs. It does not validate the physical E1 recoupling generator, its projections, Bessel coefficient or character-tail bounds, N41's signed row criterion, or large-cap runtime.

