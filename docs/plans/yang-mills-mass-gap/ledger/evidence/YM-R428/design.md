# YM-R428. Angular and width sensitivity of the O(3) row transfer

## Design before acquisition

Use isotropic beta = 0.1, 0.3, 0.6, 1, 1.2, 1.4, 1.6, 1.8, 2.
The complete core grid at each beta consists of L=2,3 with n=2,3,4,5,6,
L=4 with n=2,3,4, and L=5,6 with n=2. Also include L=5 with n=3 for every beta.
Total 144 cells. Optional capacity test L=6 n=3 at beta=0.1,1.2,2 in this order,
reported separately, never included in core files. Stop that extension on the
first failed cell or exhausted device allocation. No changes to the core after inspection.

Let q=2 n^2. Grid points on S^2 use n Gauss-Legendre nodes z on [-1,1]
and 2n equally spaced azimuths phi=j*pi/n starting at zero.
s=(sqrt(1-z^2) cos(phi),sqrt(1-z^2) sin(phi),z).
The probability weight w at each point is its Gauss weight divided by 4n.
Use the positive transfer
T = D K^(tensor L) D,
K_ab = sqrt(w_a w_b) exp(beta s_a dot s_b),
D(s_1,...,s_L)=exp((beta/2) sum_i s_i dot s_(i+1)).
Space is periodic, including BOTH directed spatial bonds at L=2.
No division by optional row constants. Time extent is infinite via power iteration.

Start the three power sequences from D times the square root of the product
weight times 1, sum x_i and sum z_i, respectively. Enforce the relevant global
odd reflection on the vector channels and normalize in Euclidean norm.
Record Rayleigh quotients and relative 2-norm residuals ||Tv-lambda v||/lambda
for unit vectors using FP64. Limit 600 iterations per sequence, residual <=1e-8.
Raw CSV header exactly beta,L,n,e,x,z,re,rx,rz
where e,x,z are eigenvalue estimates and re,rx,rz their residuals.
One row per cell per device file. Core split A contains L<=3. B contains L>=4.
Independent ARM replay of L=2 n=2,3, and CPU replay of L=3 n=2,3,
go into separate comparison files. Compare each estimate to relative 2e-7.
Use explicit full matrices for the independent small-box oracle L=2 n=2,3.
Require agreement of eigenvalues to relative 2e-7 and gaps to absolute 2e-7.
Inject a missing row and a 1% change to one small-box x eigenvalue separately.
Both must be detected. Invalid rows, incomplete core or failed replication
withhold the joint decision. Log technical repairs and any failed predictions.

## Decisions and predictions

Compute gX=log(e/x), gZ=log(e/z), split=abs(gX-gZ)/gZ.
Require 0<x,z<e and nonnegative residuals within tolerance.
All relative changes below use the finer or wider gZ as denominator.

1. At beta=0.1, L=4 n=4, predict absolute difference of gZ from
   -log(beta/3)-2*beta/3+beta^2/15 below 0.001.
2. At beta=2, L=4, predict either split at n=3 or relative change in
   gZ from n=3 to 4 above 0.01.
3. At beta=2, n=4, predict relative change in gZ from L=3 to 4 above 0.10.
4. At beta=0.1, n=4, predict relative change from L=3 to 4 below 0.01.
5. For each beta flag sensitivity if any of these exceeds 1% — split at
   L=4 n=4, change n=3 to 4 at L=4, or change L=3 to 4 at n=4.
   Passing this screen means only local stability on the tested pair.
   Give the n=5 to 6 change at L=3 as an additional diagnostic.

The vector start projects a zero-momentum observable. Its extracted rate need
not be the second eigenvalue of the full transfer. A finite angular grid
breaks continuous symmetry. The grid is the only physical approximation to
the finite-width transfer here aside from numerical solution. No truncation
of virtual bonds is used. This gives reference data for testing coarse
graining. It cannot certify infinite volume, asymptotic scaling or 4D gauge theory.

