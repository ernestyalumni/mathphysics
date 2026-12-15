# YM-R450b. Registered mixed-axis validation of the affine twist solver

The collapsed R450 benchmark at 1c85f21c had only one noncollapsed axis. Its successful masks do not test general incidence elimination. Exercise three periodic indexed shapes \((1,1,2,2),(2,2,2,2),(2,2,2,3)\), with volumes 4, 16, 24. Use zero-based shape id in this order. Lexicographic sites (last axis fastest), vertex-major four positive links and six planes \(01,02,03,12,13,23\). The mod-two face boundary is \(U_i(x)U_j(x+\hat i)U_i(x+\hat j)^{-1}U_j(x)^{-1}\) with repeated links XORed. The six-bit cohomology basis uses the same canonical seam stacks as R447 and R450.

## Fixed masks and sign fields

For each shape let F be its face count. Active-set samples, in order:

- Empty set, all faces.
- Every singleton in face order.
- The six coordinate two-tori in plane order, taking the two unlisted coordinates equal to zero.
- The union of those six two-tori.
- For \(a=16,64,128,192,240\) in ascending order and each \(j=0,\ldots,255\), activate face \(p\) iff the low byte of \(\operatorname{mix}((j+1)C+(p+1)D)\) is less than a. All operations here are on unsigned 64-bit integers, with \(C=0x9e3779b97f4a7c15,\ D=0xd1b54a32d192ed03\). The mix takes x to \((x\mathbin{\mathrm{xor}}(x\gg30))\cdot0xbf58476d1ce4e5b9\), then updates it to \((x\mathbin{\mathrm{xor}}(x\gg27))\cdot0x94d049bb133111eb\), then returns \(x\mathbin{\mathrm{xor}}(x\gg31)\). Samples may repeat and all keep their ids. The same mask sequence formula is used in each shape.

Use three deterministic sign fields, indexed 0,1,2. Field 0 is zero. For field 1 set edge bit x on edge e to the low bit of \(\operatorname{mix}((e+1)D)\), and use \(\delta x+b(37)\), where \(b(37)\) is the sum of the listed twist stacks with bits from integer 37. Field 2 adds the first indexed 01 plaquette (origin) to field 1. These are prescribed bits for the linear control, not a distribution of physical Wilson lifts.

## Independent algorithms and decisions

Primary CUDA may reuse the rank/affine-solver strategy of R450, extending it to up to 96 link columns and 144 faces. Freeze source, layout and usage before a measurement. The independent CPU reader uses the alternative cycle-space calculation. Construct dependencies of active-plaquette boundaries and evaluate each cycle's six seam periods and sign pairing. The class z is allowed if and only if all resulting equations \(h\cdot z=s(\text{cycle})\) hold. Hardcoded rank or coset fixtures may be used for checks, not to generate ordinary records.

Emit ordered \`GEOMETRY FIELD SAMPLE RANK MASK64\` per geometry, then field, then sample. MASK64 is an unsigned decimal integer with class z represented by bit z. Expected total \(3(24+1289+96+1289+144+1289)=12393\) rows. If the executable offers a pilot, use only shape 0 (3939 rows). Require exact three-way equality using both GPUs and a separately authored CPU reader. Check empty sets give rank zero and all classes, all faces give link rank \(3V-3\), and at all faces fields zero and one have singleton classes 0 and 37 while field two is inconsistent. Every pure coordinate two-torus has rank equal to its face area minus one and enforces its corresponding class bit in field 0. In every row field 1's allowed set is field 0's allowed set XOR 37 with unchanged rank. Field 2 may be inconsistent; any nonempty allowed set has the same size as field 0. For a wrap mutant remove one seam contribution on plane 01, or swap plane 01 and 23 columns after the geometry builder, keeping the sign fields from the original geometry. Require that at least one pure two-torus with its matching plane is identified as wrong. Freeze the exact chosen mutant in the source note before data.

Allow at most 180 seconds and 256 MiB per GPU or CPU in pilot and ten minutes and 256 MiB in full. Sample/claim/release. These are synthetic exact mixed-incidence controls. A later lattice-size timing experiment or a stochastic SU(2) ensemble needs its own design and decisions.
