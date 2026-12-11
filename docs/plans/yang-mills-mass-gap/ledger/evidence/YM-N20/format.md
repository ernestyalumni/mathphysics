# N20 observations and frozen record format

The source is `Rust/lattice-gauge/examples/joint_boundary_swap.rs`. Compile the existing Wilson CUDA backend with the `cuda` feature and run `joint_boundary_swap audit` before the first chain. Every retained draw uses only times 0 and n/2 for the scored spatial fields. The two chosen link slabs are copied into a two-time periodic torus. The reference spatial APE step never accesses a time neighbor. Run it once for the N18 block field and a total of n²/2 times for N08 straight-line sums.

Each stream begins with an ASCII header followed by a newline, formatted as `N20v1 n=N beta=B seed=Z start=hot|cold warm=K draws=M stride=S`. Couplings are rendered as 0, 2.3898 or 2.4734. Every field of each subsequent record is little-endian in the order below.

- One u32 update-unit counter.
- Three f64 diagnostics in order. The first is the absolute value of the mean fundamental half-trace over temporal windings based at all spatial sites at time zero. The second is the mean of the two slices' one-step plaquette blocks before binary32 conversion. The third is the mean of the six absolute final winding sums before spatial-scale normalization.
- One slice at time zero and then one at time n/2. Each consists of three f64 final winding sums in axis order and n³ f32 one-step block values. The block index is `x/2 + n*(y/2+n*(z/2))` with integer division. The record contains `76+8*n³` bytes.

The raw sum on an axis includes all (2n)² transverse bases and uses the fundamental half-trace. The neutral block is the mean of three spatial plaquettes at each of eight sites. The estimator uses binary32 block observations promoted to binary64 for arithmetic. Null and production diagnostics use the recorded binary64 series. The two boundary directions are fixed for the swap witness; stage 1 uses both crossed orders for its event threshold.

All stage parameters, eligibility gates, independent stream seeds, fitting and decision rules are specified in `design.md`. A complete file's digest refers to its zstd-compressed bytes. A truncated chain is archived separately and excluded from the complete-stream manifest.
