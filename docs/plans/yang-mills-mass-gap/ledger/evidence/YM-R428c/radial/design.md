# YM-R428c K3a. Wilson electric link at a fractional time

## Before any validation

The objective is a proof that the normalized SU(2) electric
Wilson convolution has an infinitesimal positive jump
representation on finite Fourier polynomials, with absolute
product estimates adapted to the physical orientation of K1.
All controls below are finite and do not establish that
general assertion. No fit or inference about a continuum
mass gap. The subsequent fixed-volume evolution and a
spatial-volume-independent gap require their own argument.

For twice-spin j put r_j=I_(j+1)(t)/I_j(t), h_j=-log r_j,
L_i=sum_{j=1..i} h_j and k=L_1. Use the 12 temporal arguments
t=n/10000 with n=2500,5450,10000,20000,23898,40000,80000,
160000,320000,640000,1280000,2560000. Evaluate h_j for
1<=j<=128. Compare floor(10^24 h_j) and floor(10^24 r_j)
using two independent directed methods. The first brackets
the ratios by backward continued fractions starting from
[0,1] and uses the C5b log routine. The independent method
uses power series with rigorous tails and its own log
enclosures. Require unique floors in each case. Check
strict decrease of r_j, strict increase of h_j, and
asinh((j+1/2)/t) <= h_j <= asinh((j+1)/t) via sinh and
the ratio endpoints. Check 2k<L_2<8k/3. Compare upper and
lower endpoints of theta=8-3 L_2/k using these floored
increments and outward rounding at 10^-16. This constant
is to control the fourth moment of the jump defect, and
hence higher terms uniformly in the spin labels.

## Quadratic fusion estimate

With H_i the cumulative sum of the integer h floors, d_i=i+1,
and l running from |i-j| through i+j by twos, record
  Y_ij=sum_l d_l (|H_i+H_j-H_l|+i+j).
For each 1<=i<=j<=64 require
  (H_1+1) Y_ij / (d_i d_j H_i H_j) <= 1.
Compare integer Y and the ceiling of the ratio at 10^-16.
The i+j error uses that both omitted nonnegative sums are
bounded by i+j. Compare to the exact second moment in the
fundamental case. Include all channel dimensions, including
the singlet. Test a lost top channel and a lost multiplicity.

## Conditional positivity

Consider the covariance of the central functions chi_i-d_i
under the limiting sum of jump measures. Up to the scale
10^24 its proposed entry and an absolute entry error are
  G_ij=d_i d_j (H_i+H_j) - sum_l d_l H_l,
  E_ij=d_i d_j (i+j).
For each m in 1,2,4,6,8,12 use the m by m block i,j>=1.
Let rho_m be the largest row sum of E on this block.
Record rho_m and the index of the first nonpositive
leading determinant of G-rho_m I, using zero for no such
index. Compare exact integers for each sign decision by
two independent methods. A positive test at this precision
certifies strict positivity. Failure means unresolved, even
if an uncorrected matrix appears positive. Test a wrong
fusion sign, a missing perturbation guard, and a broken
log increment or recurrence. For each t also test the
unphysical replacement L_i=i^3*k using G_11 alone.

One low-priority CPU core. Freeze the design and both
readers before measurement. Require all canonical rows
to match across model families. Report failures intact.

## Predictions

1. All directed floors agree. All the ratio and logarithm
   inequalities pass at every spin in the grid.
2. All Y tests pass. The largest tested ratio over the
   whole grid occurs at i=j=1 at the largest t.
3. The theta intervals decrease strictly on the t grid
   with theta<0.01 at 256.
4. Every size-two covariance block passes. Some size-12
   blocks are unresolved at this precision.
5. The cubic replacement fails conditional positivity at
   every temporal coupling.
