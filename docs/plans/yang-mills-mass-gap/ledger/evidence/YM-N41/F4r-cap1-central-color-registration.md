# N41F4r prospective cap-one total-color central-weight regression

The reviewed paper reduction N41F4 b3eb65809 and direct center-product formula d03a3626c reduce invariant ancestor pair matrices to one central magnetic weight per total color. This CPU regression tests both exact reconstructions before higher-cap use, on the already independently verified complete physical cap-one direct Fourier coefficient space (F2 f22b1d62f). The source is total_color_cap1_regression.py. It uses the E0 rational embeddings/metric duals and the unchanged F2 open-row and physical grid source. It does not read F2 coefficient values, previous output tables or compare a new physical fixture.

## Fixed basis and counts

Use K=1 full three-rim physical-grid20 with the same nine locked coefficients as F2. The original ancestor label is three forward matrix entries (n,p,q) in E0 averaged symmetric-power. Total color keys are

    n1,n2,n3,r1,r2,r3,ell,R,A

where the three local colors r_i, intermediate ell and total color R are **twice-spin labels**, all even. A is the magnetic position 0 through R; zero magnetic weight is A=R/2, never position zero except R=0. The local basis decomposition uses the exact E1 forward-entry decomposition into color values, followed by the E0 embedding columns for coupling r1,r2 to ell and ell,r3 to R. For coefficient vectors this is the transpose of the corresponding value decomposition. The inverse expansion of the total-color value functions uses both E0 dual couplings and the exact local color inverse factors. Retain all degree, local color and intermediate ell labels.

Predict total dimension 125, zero magnetic weight rows 45, multiplicities (15,21,8,1) for R=0,2,4,6, and sum of full same-color multiplicity squares 731. Verify the complete forward/inverse maps exactly in both composition orders on all 125 basis keys. A raw zero magnetic charge row has sum_i(p_i-q_i)=0, so only those 45 original raw rows feed the 45 transformed center rows. Preserve every allowed center row and multiplicity even if its physical coefficient row is zero.

## Two exact reconstructions and controls

Independently from the old full-ancestor raw pair contraction (which is also recomputed from the same exact open row source), compute the reduced same-R pair matrices using only m=0 rows.

1. **Full coefficient-dual metric reconstruction.** For fixed reduced pair at R, reconstruct all allowed magnetic positions A, R-A by multiplying the same reduced center coefficient by
   \[
    (-1)^{A-R/2}\binom{R}{R/2}/\binom{R}{A}.
   \]
   Expand both total-color basis values through their exact dual back into the original ancestor basis. The entire raw pair coefficient matrix must now exactly equal the old raw paired contraction for each of Z,U,V,U0,V0, with all zeros compared logically. Apply the F2 ancestor pair fusion and final singlet extraction to both and compare every complete invariant Fourier coefficient.

2. **Direct center projection, formula (5).** Multiply each reduced same-R center pair coefficient by R+1 (dimension), expand the two center ancestor value functions, and apply the final ancestor product-and-singlet map directly, without explicitly reconstructing the other magnetic weights. All six Fourier tables must agree with the old F2 route. The linear M uses only R=0 and its complete multiplicity entries.

The coefficient-side invariant metric is separately checked by exact conjugation using the fixed noncentral rational group element Q of the earlier N41 fixtures. Its dual transformation uses the inverse-transpose matrix. Also use an explicit antisymmetric raw pair coefficient (constant times a nontrivial color, minus the switched pair), which vanishes after evaluating the polynomial product but has nonzero unmatched total-color components. This tests the distinction between invariance of the raw tensor and invariance of its evaluated polynomial.

Registered mutations, tested on V where all required channels are present: use the reciprocal metric reconstruction ratio (value-side instead of coefficient-side), omit the factor R+1 in the direct center projection, and confuse position A=0 with the center magnetic weight. Each must fail its corresponding exact equality. The old F2 full-pair counts and 594 Fourier fields are known-target regression controls, not new model predictions. The source itself reads none of the old outputs.

## Exact output schemas and independent comparison

One new output directory. Sparse forward.csv and inverse.csv both have header

    n1,p1,q1,n2,p2,q2,n3,p3,q3,tn1,tn2,tn3,r1,r2,r3,ell,R,A,num,den

They store the nonzero rational map entries sorted by the combined raw-label/total-label key. Forward maps each raw basis function to its total-color value functions; inverse maps each total-color basis value function to its raw basis functions. Both use the same order of the two label keys for canonical comparison. The coefficient-side transform of H applies the transpose of forward. The independent closed-binomial map generator must match every exact entry and inverse relation.

reduced-mean.csv header

    n1,n2,n3,r1,r2,r3,ell,R,A,re_num,re_den,im_num,im_den

emits all 15 invariant center keys in lex order, including zeros. reduced-pairs.csv header

    moment,l_n1,l_n2,l_n3,l_r1,l_r2,l_r3,l_ell,l_R,l_A,r_n1,r_n2,r_n3,r_r1,r_r2,r_r3,r_ell,r_R,r_A,re_num,re_den,im_num,im_den

emits all 731 logical same-color center pairs for each of Z,U,V,U0,V0, including zeros. Order moment, R, then left and right total-label keys lexicographic within R. Each matrix/component fraction is reduced with positive denominator. old-pair.csv, full-metric.csv, central-project.csv each repeat the F2 exact Fourier output header and all 594 rows in the same lex key/moment order. stats.json records the exact grid20 coefficient strings, raw and central H support counts and paired coefficient counts.

The separately frozen independent total-color reader checks the exact maps and metric normalization without using the primary map implementation, checks the noncentral invariant and mutation controls, and may reconstruct the full Fourier output from the sealed reduced pair/mean files with its independent dual/projection maps. Require both metric and direct center reconstructions to equal the prior already verified F2 Fourier table (SHA 011f6d4ced470b6a2e2e210ea834aae438e50e158d0154d4298058d4f4f88e2b), or equivalently all its 594 independently recovered chart coefficients via F1. Compare every field after the independently prepared outputs seal. A primary assertion failure or any map/value mismatch is unresolved. Exact physical reduced coefficients remain in the private evidence archive; public branch receipts may record hash commitments and aggregate controls.

## Resource scope

One niced desktop CPU, wall cap 300 s, 512 MiB virtual-memory cap, fresh ym-mon and recorded claim/release. No GPU, no change of cutoff, no new physical ancestor evaluation. Freeze the two source families before any computation, and use PI dispatch:

    python3 -B total_color_cap1_regression.py NEW_OUTPUT_DIRECTORY

Record exact source/output hashes, wall/RSS, support counts, mutation decisions and failure/partial files. No retries or cap extension without prospective amendment. The independent map and reconstruction source has its own separately frozen limits. A successful result validates central-weight compression of the complete cap-one physical ancestor coefficient matrices and direct center-product projector, a required control for larger-spin exact tensor work. It does not establish cap-two total-color throughput or the uniform signed physical row theorem.
