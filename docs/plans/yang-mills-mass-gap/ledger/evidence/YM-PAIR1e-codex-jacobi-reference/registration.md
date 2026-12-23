# PAIR1e independent analytic Jacobi disk reference (fallback/third reader)

Source-only prospective freeze from b0685949's fixed-grid registration and the mathematical note YM-PAIR1e-strict-half-certificate-design. Neither primary code/output nor Kimi output has been opened. No execution/import check. This independently authored same-family reader can serve as a fallback or third diagnostic reader; alternate-family validation is still required for relying on results.

## Exact basis and diagnostic algorithm

Write the disk in polar coordinates with u=s^2+t^2 and angle phi, and w=1-u. Haar on S^3 has independent normalized du on [0,1], uniform disk angle phi and uniform transverse angle. Let m be nonnegative transverse frequency, ell nonnegative disk frequency, and k nonnegative radial index, j=m+ell+2k<=J. The real disk block uses w^(m/2) u^(ell/2) P_k^(m,ell)(2u-1) with the constant axial angle for ell=0, or sqrt(2)cos(ell phi) and sqrt(2)sin(ell phi) for ell>0. The inverse squared radial normalization is (k+m)!(k+ell)! / [(2k+m+ell+1) k! (k+m+ell)!]. Compute the Jacobi polynomial by its finite binomial sum. This gives a Haar harmonic basis of degree j; orthogonality to lower total degrees follows from Jacobi orthogonality and the two angular frequencies. The transverse harmonic is normalized separately, so there is no further sqrt(2) factor in its disk Gram. Its two identical real blocks for m>0 are represented by multiplicity two.

Use normalized central cap coefficients rho_j(beta)=I_(j+1)(beta)/I_1(beta), with overall Z(beta) omitted consistently. Evaluate the factored positive Bessel series and their bounded residuals in double precision. Linear tilt weights use the analytic normalizers Z(|b|), Z(|d|). The analytic cap normalizer on each disk point is the sum of (j+1)rho_j(beta)rho_j(|field|)U_j(x dot unit_field); the zero field constant follows directly. Use the positive specified Gauss-Legendre u and equispaced-angle disk quadrature. Independently diagonalize the two symmetric Gram matrices and compute the singular values of diag(sqrt λ_X) V_X^T diag(rho_degree) V_Y diag(sqrt λ_Y) by NumPy SVD. No primary monomial orthogonalization, Gram Cholesky, or primary source is used.

## Registered grid, controls, selection and caps

All exact 606 main grid keys at J8,n16,N48, then swap and reverse controls in registered order. Each m block is sorted descending and output with exact multiplicity in the shared long CSV schema. Per-key row counts 165/286/455 and multiplicity-expanded ranks 285/506/819 for tiers1/2/3. Require Haar basis orthogonality within 1e-10 at each numerical quadrature (additional manufactured identity check, no physical inference), positive finite cap normalizers and Gram eigenvalues, exact spectrum coverage and the registered top, second, zero-field and invariance controls. At zero field also compare the full per-block singular values to the exact defining positive-series eigenvalues within 1e-8. Preserve all diagnostic rows and report violations; no adaptive points or repeats. At repeat tiers retain all selected scores and ranking, and report any tier3 score above one half as a candidate only.

For tiers2/3 accept only a separately frozen selection file and its exact SHA256, using the agreed schema PAIR1e-selection-v1, tier1_primary_sha256, tier1_independent_sha256, and ordered keys objects with i,j,c. Require 8 or9 distinct registered keys in original grid order, including zero. The primary/external selection must be made only after the required Tier1 seals agree. This reader creates no selection. J10,n24,N72 at Tier2; J12,n32,N96 at Tier3. The external comparison/selection evaluates all readers according to the same sealed schema and checks the registered between-tier change flag.

One Python/NumPy process, BLAS threads set to one before NumPy import, nice19, 300s wall/1GiB virtual cap per tier as registered, fresh ym-mon and CPU claim/release before each invocation, no GPU. Preserve any partial or failed output and do not rerun under the same registration. This reader has no directed numerical error certification, no uniform field claim, and no native Wilson data.

Source SHA256 501b894f186a9ba1b8dc0f6431b9b836b693fce925ee4fb717c6edf6a2095f99.

CLI:

    python3 -B jacobi_reference.py --tier 1 --output NEW_CSV
    python3 -B jacobi_reference.py --tier 2 --output NEW_CSV --selection FROZEN_JSON --selection-sha256 FROZEN_SHA

Use the identical frozen selection for tier3. CSV uses exclusive creation with flush after each key, and a separate JSON diagnostics receipt goes to stdout. No execution until source freezes and separate PI dispatch.
