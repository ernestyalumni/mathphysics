# YM-N39. Exact complete sparse-polynomial Gram on the SU(2) corner

## Result

The modular sparse-polynomial backend reproduces the complete raw 47-state N38e physical basis Gram at three spatial couplings beta=0,1/10,1/2. Both RTX devices independently execute the same finite arithmetic and produce byte-identical residue streams. Every reconstructed Gram entry (3384 upper entries across the grid) also equals the independently authored CPU oracle, and a third, separate Opus reader on the Mac reproduces that entire oracle byte-for-byte. The full raw Haar Gram has the supplied state norms on the diagonal, with zero off-diagonal entries. All three complete matrices pass strict positive definiteness in exact integer arithmetic. The eight-state N37 regression also passes all 108 independent moment comparisons.

## Labels

**Verified** finite arithmetic, through the three independent implementations (GPU sparse cubature, N38e CPU polynomial moments, Opus independent Gram integration reported by the coordinator) and two GPU architecture replays. The separate signed-feature direct check in the N38e review is outside this computation. The explicit complex-coefficient support is implemented but the registered fixtures use real primitive coefficients.

## Evidence

Registration and prediction ce4fbc74c, CUDA/CRT source freeze e2269c02d, based on fixed N37 dependency cb4cb17e2. The input feature basis and CPU Gram are the separately frozen N38e evidence. That dependency is not introduced into the production library. See `ledger/evidence/YM-N39/result.md` for complete commands, hashes and row counts. The N39 GPU source was frozen before viewing the CPU Gram output.

For each raw polynomial f_i, rescale by its common rational coefficient denominator d_i so P_i=d_i f_i has integer Gaussian coefficients. Product Haar and the positive 48-point N37 rule integrate h'² conjugate(P_i)P_j exactly through degree six in each chord. Each scaled moment N_ij=192³ int h'² conjugate(P_i)P_j has integer real and imaginary parts and each component absolute bound 192³(A'+B')^6 L_i L_j, where L_i is the coefficient absolute sum. The CRT modulus exceeds twice this bound. The GPU precomputes local monomials and all feature vectors independently of spatial coupling and reduces each upper entry exactly modulo each chosen prime. Divide the signed reconstructed components by 192³ D^6 d_i d_j to obtain the original raw Gram. There is no floating quadrature uncertainty. The Haar orthogonality and strict positive-definiteness checks are done after reconstructing all rational entries.

The 47-state calculation used 1838 terms and three moduli. The regression uses 32 terms and two moduli, and compares to the earlier independent Opus 4-moment tensor with two constant feature indices. The modular backend accepts exponents through degree two per chord, handles rational real and imaginary coefficients, and preserves the input state order. Its GPU memory is bounded by the feature table; for the 47-state grid explicit buffers are below 64 MiB excluding the CUDA runtime context.

## Not done / not checked

This is the complete spatial Gram for the positive temporal degree-two basis, prior to the normalized prediction denominator integrals. A degree-seven cubature does not contract higher-order reciprocal polynomials in that 47-state basis. In the next pilot, a directed constant approximation to both numerator and denominator can reuse this Gram with explicit form errors. The result concerns the finite open three-face geometry and the local polynomial approximation, with no ordinary Wilson or continuum gap claim.
