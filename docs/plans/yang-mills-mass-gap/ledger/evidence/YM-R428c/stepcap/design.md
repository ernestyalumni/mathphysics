# YM-R428c K4e. Wilson spin registers at finite temporal coupling

## Scope

Keep K4d unchanged. Take the physical SU(2) transfer
A=sqrt(D) exp(s M) sqrt(D) at temporal Wilson coupling t
and spatial coupling s, including every flux sector.
Use the same per-link cutoff J as K4d. This compresses A
in the electric basis. It leaves the spatial Wilson integral
exact. Compare the original scaled excitation rates
t log(lambda_0/lambda_j) to their compressed counterparts
in a full spectral window. Also bound the relative full
trace loss at even period p. All rates and cutoffs refer
to the fixed spatial lattice. No contraction is presumed.

Test two controls. Variant 0 allows unrestricted resting
links outside a marked bond. Variant 1 also uses the two
endpoint stars as a return constraint. The angular-momentum
ladder is the half-line with a boundary at zero. In particular
the two-step paths out of zero have different multiplicity
from the two-step paths out of spin one. No lower bound on
the actual loss is inferred from any failed sufficient test.
The proposed window coverage for st<=1/4 and t>=64 uses
a separate analytic argument. It is not assumed in the
arithmetic comparisons.

## Arithmetic contract

All numbers below are rational except the explicitly rounded
elementary inputs. Q=10^24, up(x)=ceil(Q*x)/Q and
dn(x)=floor(Q*x)/Q. All later rational operations are exact
unless up or dn is indicated. Use M=32 and indices i=0..M
with i=M representing the whole high tail. Cases, in order
with ID starting at 0, are

- for t=1,2,4,8,16,32,64,128,256,512,1024, in order,
  for u=1/16,1/4,1,4 in order, take (t,s=u/t,p=4t),
- (t=23898/10000,s,p=6) for s=0,1/100,1/25,t,
- (t,s=t,p) for (t,p)=(24734/10000,8),(13/5,16),
  (3,32),(4,64).

I_n is the modified Bessel function of the first kind.
Set a_i=up(I_(i+1)(t)/I_1(t)), X=up(a_1^p),
z_i=up(sqrt(a_i)), c=up(exp(16s)), and r_E=dn(exp(-E/t))
for E=0,8. In particular a_0=z_0=r_0=1. For i,j<M set
G_ij=up(I_|i-j|(4s)-I_(i+j+2)(4s)), and for i<M set
G_iM=G_Mi=up(sum_(k=M-i..M+i+1) I_k(4s)).
G_MM=up(exp(4s)). For each of two modes W and T
use the following marked weights w_i and star factors b_i.

* W has w_i=z_i and b_i=a_q^(5-l) a_(q+1)^l
  with q,l=divmod(i,5). Use even at i=M.
* T has w_i=z_i up((i+1)^(1/p)) for i<M.
  At M use w_M=z_M up(((M+1)^2 (1+X)/(1-X)^3)^(1/(2p))).
  If 4X<1 set
  b_i=up((binom(i+4,4) (4X)^i/(1-4X)^5)^(1/p)).
  Otherwise use b_i=1. The calculated w_i and W b_i
  are exact products without extra rounding.

For variant v=0 set all b_i to one. For v=1 use them as
given. Set U_ij=up(G_ij w_i w_j min(1,c b_i b_j)).
Make separate calculations for W0, W8, T. W0 and W8
use the W matrix with r=r_0 and r=r_8 respectively.

* W starts at h_i=1. Perform 96 simultaneous iterations.
  If r>U_ii take the next h_i as the smaller of its old
  value and up(sum_(j!=i) U_ij h_j /(r-U_ii)).
  Otherwise keep the old value. Use H_i=D_i=h_i at
  the end.
* T starts at f_i(0)=1 and uses
  f_i(l+1)=min(1,up(sum_j U_ij f_j(l))).
  Use H_i=f_i(p/2), D_i=f_i(p/2-1).

For each spatial side L=6,12 and J=0..31 take N=3L^3,
v0=N sum_(i>J) H_i² and
C=N sum_(i<=J<j) U_ij min(H_i D_j,D_i H_j).
In W when v0<1 take
  y=min(v0, ((1-r) v0²/4+C)/((1-v0) r)),
  e=t*y/(1-y).
When v0>=1 the W error is undefined. In T take
  e=min(1,p*v0,v0+p*C).
These estimates concern absolute scaled rate error (W)
or relative heat trace loss (T). In W0 the same error
controls t log(lambda_0/mu_0). Test e<=1/d for
d=360,10^6,10^12. First passing cap J or -1 if absent.

Output space-separated rows in any order. Parameters
v are 0 or 1 and mode names are W0,W8,T. All fields
other than tags and mode names are integers. For each
case print one A row per i and one G row per i<=j.
For each case, variant and mode print one U row per
i<=j and one F row per i. At each L print one R row
per J and one K row per denominator.

    A ID i Q*a_i Q*z_i Q*X Q*c Q*r_8
    G ID i j Q*G_ij
    U ID v mode i j Q*U_ij
    F ID v mode i Q*H_i Q*D_i
    R ID v mode L J ceil(Q*v0) ceil(Q*C) ceil(Q*e)
    K ID v mode L d answer

Use -1 for the last field of R when e is undefined.
Never use this sentinel in the acceptance test.

## Decisions and controls

The primary reader must prove all elementary roundings.
The second reader may use high-precision elementary functions
with exact rational or integer updates for the recursions.
Every row must agree between the independent model families.
Reject a deleted half-line boundary, a missing tail lump,
a single endpoint return factor, a missing adjacent time
step, a missing p and the acceptance of undefined errors.
Freeze the implementations before one low-priority CPU run.
Retain the logs of failed attempts and any correction.

## Predictions

1. At L=6, u=1/4, t=256, variant 1, the 10^-6 target
   passes by J=6 in W8 and by J=6 in T. Neither case
   requires 32. The W0 threshold passes by J=5.
2. At u=1/4,L=6,t=64,128,256,512,1024 the W8 and T
   J values for 10^-6 vary by no more than two within
   each mode. A fixed cap suffices on this grid.
3. At t=2.3898,s=t,p=6,L=12 neither W8 nor T certifies
   the 10^-6 target at J=5. At s=.01 on that box T
   passes by J=6. Compare the isotropic results to I
   with the electric-only and all-face distinctions intact.
4. There is a strict improvement in the first passing
   J from using the stars at a W test and at a T test.
   At u=4, t>=64 some 10^-6 W8 tests need J>10.
5. At s=0 the W0 error is zero and all W errors vanish
   above the largest potentially included free spin.
   The T bound may still be positive.
