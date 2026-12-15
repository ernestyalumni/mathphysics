# YM-R504. Exact hard-flat Wilson temporal-covariance pilot

## Geometry and chain

Use a fine \(8\times4^3\) periodic lattice, with time direction zero.
The coarse temporal period is four and the coarse spatial volume is
eight. Fix all first-parity forest links and all positive second halves
of the straight factor-two observations to the identity. Only the
remaining free links are updated. This is the hard flat fiber of
R488 and R501. The calculation is separate from the ordinary Wilson
measurements and from N22.

Use the native Wilson CUDA C ABI with the masked class list of R491.
One class contains one link direction and a fixed transverse parity.
The positive and negative neighbors are computed with mixed-radix
coordinates, with time varying fastest. In cell order use
\(\beta=0,8,32\), with replica indices 0 through 3 for each cell.
Even replicas start with independent Haar free links and odd ones
start at identity. Use the chain seed
\(9504000000+10000\,\mathrm{CELL}+100\,\mathrm{REPLICA}\).
Use the R491 independent hot stream tag
`0xa83cf6d1d03576e9` XOR the chain seed.

Each composite update consists of native heat bath followed by two
native overrelaxation sweeps. Increment the native sweep counter once
per sweep starting at zero. Burn 4096 composite updates and save 512
frames at stride 16, with the first frame after one full stride.
Run replicas 0 and 1 on the desktop and replicas 2 and 3 on the
laptop. Each GPU can process its own chains sequentially.

## Marks and stream

The mark at coarse coordinates \((t,x,y,z)\) is on the positive
direction-2 link at fine coordinates \((2t,2x+1,2y,2z)\).
Its forest parity has bit 1 set and bits 0, 2, 3 clear, so it is
a free link. For positive \(\beta\) record the R488 mark
\(f=\min\{1,\beta(1-q_0)\}\), using the scalar quaternion part.
At \(\beta=0\) record the Haar control \(f=(1-q_0)/2\).
Clip \(q_0\) to \([-1,1]\) after checking the full field for finite
unit quaternions and bitwise identity on fixed links.

Each chain emits one ASCII header with a final newline.

```text
R504 CELL BETA REPLICA SEED L0 L1 L2 L3 BURN FRAMES STRIDE NMARK NAUDIT
```

Each frame begins with 32 IEEE 754 little-endian binary64 mark
scalars. The fastest mark coordinate is \(x\), then \(y\), \(z\),
and \(t\). At frames \(0,1,15,31,63,127,255,511\) only, append
the full field to that frame. The raw field has 2048 quaternions,
four little-endian binary64 components per quaternion, scalar
first. Link direction varies fastest within a site and site
coordinate zero varies fastest. For fine coordinates \(v_\mu\)
and direction \(\mu\), the site is
\(v_0+8(v_1+4(v_2+4v_3))\) and the link is four times that
site plus \(\mu\). Thus each audit field uses 65536 payload
bytes. Each complete chain has 655360 payload bytes, excluding
the ASCII header. The core stores 7864320 payload bytes, plus
headers and logs. Write raw streams and bulky receipts privately.

The primary and independent readers check the complete header,
seed, per-frame counts, EOF, and mark ranges. The independent
reader reconstructs the forest mask and the requested mark
links directly from the mixed radices and directions. On all
audit fields check fixed links and finite unit norm to absolute
\(10^{-10}\) in the squared norm. Recover all 32 marks from
each audit field and require agreement within \(2\cdot10^{-12}\).
The expected totals are 6144 mark frames, 196608 scalar marks,
and 3072 audited scalar marks across all 12 chains.

## Reduction and registered decisions

For each frame let \(M\) be the mean of all 32 marks. For
\(k=0,1,2,3\), let
\[
 P_k=\frac1{32}\sum_{t,x,y,z}
              f(t,x,y,z)f(t+k\bmod4,x,y,z).
\]
Each reader emits \(M\) and all \(P_k\) per frame. Require
pairwise agreement to absolute \(2\cdot10^{-12}\) and
\(|P_1-P_3|\le2\cdot10^{-12}\) on every frame. The latter
identity is the exact cyclic equality of the two products.
For each specified pool reduce
\(\widehat C_k=\langle P_k\rangle-\langle M\rangle^2\).
Take both means within the same pool. Compute cell means and
covariances using the four chains with equal weight, and
separately for each full chain, each half, and each disjoint
block of lengths \(16,32,64,128\), with blocks starting at
frame zero. Report block standard deviations of \(M\) and
each \(\widehat C_k\) within each cell and block length,
where the entries are the block-level estimates. Report the
largest differences of the two chain halves and the two
pooled halves. The block covariance mean need not agree with
the full covariance due to the squared empirical mean.

At \(\beta=0\), the free links are independent Haar in the
target law. For the scalar part of a uniform unit quaternion
\(\mathbb E q_0=0\) and \(\mathbb E q_0^2=1/4\). Thus the
control mean is \(1/2\), its variance is \(1/16\), and each
nonzero lag has zero covariance because its marked links are
distinct. Predict the pooled control mean within .008 and
the variance and each nonzero lag within .006 of their
respective exact targets. Also predict that each control
replica's half differences in the mean and every covariance
are at most .02.

For either interacting cell, predict that the largest
individual-chain half shifts are at most .08 in mean and
.06 in any connected covariance, and that the corresponding
pooled half shifts are at most .04 and .03. At both
interacting cells predict that every length-128 block is
within .12 of its chain mean and .10 of its chain covariance
at every lag. Flag every violation and report the unrounded
raw diagnostics.

For a positive exact finite-period transfer with a real mark,
centering at the finite-period mean gives covariance terms
\(|(f_c)_{ij}|^2 t_i^k t_j^{4-k}\). Pairing \(i,j\) gives
a nonnegative sequence decreasing from contact to the
midpoint. Predict the pooled measurements of both interacting
cells satisfy \(C_0\ge C_1\ge C_2\ge0\) to additive .012 in
each of the three inequalities. At \(\beta=32\) also predict
\(C_0\ge.015\), \(C_1\le C_0/2+.010\) and
\(C_2\le C_0/3+.010\). The last three comparisons are
pilot targets for suppression from contact.

Do not acquire data until the sampler, source digests,
both readers and the comparison are frozen. Use the separate
hardware claims and fresh device snapshots before launches.
If any arithmetic or replay gate fails, preserve the
registered result and diagnose before interpreting the
statistics. The half and block gates are descriptive
stability checks and give no calibrated equilibrium
uncertainty. The finite-period pilot cannot test the
large-period or uniform-in-\(\beta\) bounds, certify
spectral support, or infer a physical gap.

## Native source pin

Use `Rust/lattice-gauge/cuda/su2_update.cu` from master
`eda09aee` with SHA-256
`08051dbb0d2b2fb5332aebd2e275748f37da4e0b653ec0a07e8f49aed58f4de0`.
The digest matches the stock update pinned by the earlier
R491 seal. The sampler is a new wrapper for the same
unmodified update path.
