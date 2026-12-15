# YM-R428 addendum. Higher-order tensor renormalization group (HOTRG)

The direct row data were already seen. Register an additional, distinct test before blocking.
Use the same isotropic probability measure. For beta in {0.1,0.6,1.2,1.4,1.6,2},
initial harmonic cutoff ell in {2,3}, bond dimension cap D in {9,16},
compute L=2,4,8,16,32,64. Total 144 rows, including unresolved cases.
No substitution of D for a spin cutoff or use of fitted gap constants.

The leg functions are real spherical harmonics orthonormal for probability
area measure times sqrt(i_l(beta)), i_l the modified spherical Bessel function.
Integrate their fourth product by Gauss-Legendre order 8 and 16 azimuths.
After summing azimuth the surviving polynomials have degree at most 12.
At L=2 the transfer is formed directly. To double L, block in space then
time with the same isometry on paired opposite legs. For a stack of two
tensors, retain leading modes of the paired left-leg Gram matrix, resolving
global spin inversion. Do not knowingly bisect degenerate eigenvalue
groups at the cutoff (relative threshold 1e-8). Remove Gram eigenvalues
below 1e-14 times the largest. Rescale each tensor by a common positive
number. Report actual ranks and local discarded Gram weights. These weights
are diagnostics only. They do not bound the final spectrum.

Contract two spatially periodic blocks to a time transfer of stride s=L/2.
Determine the top even and odd eigenvalues e,o by diagonalization in
inversion blocks after symmetrization. Record also the next two odd
eigenvalues o2,o3 (zero for missing values), relative Frobenius asymmetry
asym and relative forbidden opposite-parity norm leak before symmetrization.
Store min_eig as smallest eigenvalue of the symmetrized sector blocks divided
by e. Record missing odd sectors by zeros. CSV header:
beta,ell,D,L,e,o,o2,o3,asym,leak,min_eig,h,v,loss
where h,v are actual horizontal and vertical ranks and loss is the larger
discarded fraction of this step (0 for L=2). A positive ratio is resolved
only if 1e-10 < o/e < 1, asym and leak <=1e-8, min_eig >= -1e-8, and
max(abs(o2-o),abs(o3-o)) <= 1e-5*o. Compute g=log(e/o)/s.
Report unresolved rows without using them to infer larger-volume gaps.
A resolved row is still only a candidate odd-channel estimate.

Controls. Check the L=2 result is independent of D within 1e-10 absolute.
Independently compare at L=2 with the nonzero spectrum from product-grid
spin variables and a Legendre-expanded kernel at the identical cutoff.
Require absolute log gap agreement within 2e-8. Test the no-compression
identity at beta=1.2, ell=1 by blocking a two-site transfer once in time
without discarding any horizontal pairs, comparing its spectrum to the
square before blocking, normalized by the respective largest eigenvalue,
absolute tolerance 1e-10. A wrong stride (1 instead of 2) must fail to
reproduce the original gap to 1e-3. Withhold decisions on control failure.

Predictions for ell=3. H1 at L=4 beta=0.1 D=16 resolves within 1% of the
direct n=4 z gap. H2 at L=4 beta=2 D=9 fails the same test or is unresolved.
H3 at L=32 beta=1.4 D=9 vs D=16 changes g by over 2% (denominator D=16)
or at least one is unresolved. Report for every beta the L=32 and L=64
D dependence, ell dependence at D=16, and L=32 to 64 change at ell=3 D=16,
using the finer result as denominator. Screen a beta for further study only
if all these changes and its L=4 direct mismatch at ell=3 D=16 are at most
2%, with every comparison resolved. A screen pass cannot establish scaling.

Paired moment check. At beta=1.2 and ell=1 use L=4. Form the uncompressed
periodic one-row matrix in the 4^4 basis and square it. Compare that stride-2
matrix with HOTRG at caps 9 and 16, disabling the tiny-eigenvalue cutoff for
this check and using no cap loss at 16. Carry the scalar tensor normalization.
Report log Tr(T), log Tr(T^2), log Tr(T^4) of the stride-2 operator,
the ratio Tr(T^4)/Tr(T^2)^2 and log(lambda0/lambda1)/2. Require all five
to agree with the direct calculation within 1e-8 absolute at cap 16.
Record cap 9 differences as diagnostics without a certification claim.

