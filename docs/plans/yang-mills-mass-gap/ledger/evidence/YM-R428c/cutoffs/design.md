# YM-R428c K4d. SU(2) Hamiltonian register error at fixed spatial mesh

## Claim and comparison scope

Take the physical product rotor on a periodic cubic graph L>=3,
N=3 L^3. In K1 units H=K-uM, k_i=i(i+2)/2, i twice-spin,
X=Tr/2, M=sum of X around elementary faces. Remove all labels
above J on every link in one common orthogonal compression. Use
all gauge-invariant vectors and all fluxes. Aim to bound

* the omitted squared norm anywhere in the original spectral
  window up to E above the uncut vacuum,
* the absolute displacement of each ordered level of H in
  that window, counting multiplicities,
* the relative loss of the full heat trace at inverse time B.

These tests have no spatial or joint continuum interpretation.
The numbers are sufficient bounds. There is no measured spectrum
here. The comparator in the window is the SU(2) adaptation of
the local spectral recursion used in Liang and Qian (arXiv
2611.14188) for compact U(1). Use no converse from that paper.
Compare a gauge-compensated recursion using both endpoint stars,
a complex rotation in time, and a thermal trace recursion based
on Schatten norms. These proof steps require separate audit.

## Rules for the two independent arithmetic readers

Use exact rational values u in
{1/256,1/16,1/4,39/100,1,4,16,256,65536,100000000}.
For each take modes W (spectral window E=0,6,8,32) and
T (thermal B=1,2,4). Use i from 1 through I inclusive,
where I=64 for u<=4, 256 for u=16,256, 1024 for u=65536
and 4096 otherwise. For each i bound the amplitude at
twice-spins >=i. For T the amplitude is the square root
of a probability in the full physical Gibbs state. Use the
caps J=i-1. Every amplitude at i=0 equals 1. The common
amplitude scale is Q=10^24. Round up individually at Q,
clamp above one, and feed the rounded values forward.

1. For both modes use tilts a=r/2048. Make the integer
   list of r from 1..32 and j 2^h for j=17..32 and
   h=1..11. Also use the zero tilt with cost zero.
   For W set
     P(a)=2 a sqrt(2E)+16 sqrt(u) (cosh(a/2)-1).
   For T set
     P(a)=2 a²/B+min(16 sqrt(u) (cosh(a/2)-1),
                       4 B u (sinh(a)/a-1)).
   Round P up at 10^25. Maximize x=2ia-P(a), choosing
   the smallest tilt at a tie. Compute
     A_i=min(1,sqrt(1+4ia) exp(-min(x/2,80))).
   Round as above. Keep the selected r and 10^25 x.
   This uses a weaker elementary bound for the normalized
   character, with no subtraction of its vacuum term.
2. W only. Put
     d0=k_i-E-4u,
     d=max(d0,k_i+i²/5+2i-E-20u).
   The basic amplitude C_i is 1 when d0<=0, else
   min(1,2u C_(i-1)/d0). The combined amplitude F_i
   is A_i when d<=0 and otherwise
   min(A_i,2u F_(i-1)/d), using the same upward rule.
3. T only. At u<=4 set D_i=k_i-4u-(i+1)/B. Take
   n the largest i with D_i<=0, or zero if absent.
   For i<=n take C_i=1. For i>=n define g_n=0,
   g_j=D_j for j>n, and
     R_j=ceil(10^40 exp(-min(B g_j/2,100)))/10^40.
   For i>n set
     C_i=min(1, sum_(j=n..i) R_j product_(l=j+1..i)
                              2u/(g_l-g_j)).
   Sum exactly before the final upward rounding. Here
   C_(i-1) itself is not an input to C_i. At u>4 use
   C_i=1 throughout as an inert comparator. In T put
   F_i=min(A_i,C_i).
4. For each amplitude sequence Y=A,C,F and each spatial
   side L in {4,6,12,64} compute v=N Y_i². For W use
     e=(E v+2u N Y_i Y_(i-1))/(1-v) when v<1.
   For T use e=v+2u B N Y_i Y_(i-1). Test e<=epsilon
   for epsilon=1/360,1/10^6,1/10^12. For each report
   the first passing J, or -1 if none. Use exact comparisons.
   Also record the combined v and e, rounded UP at Q,
   at J=3,4,5,8,12,16,24,32,48,63 with -1 for an
   undefined e. An unresolved upper bound gives no
   corresponding lower bound on actual error.

Require both model families to agree exactly on all integer
rows. The producer uses rational series bounds, with directed
fixed point recurrences allowed. The second reader may use
high-precision arithmetic for the elementary functions. Rely
on the verified rational enclosures for rounding decisions.
Check that missing endpoint compensation, a missing adjacent
amplitude, one spatial direction instead of three, a missing
factor of two in the tilt and a reversed rounding cause
detectable errors. Preserve each failure and its correction.
Freeze the code before execution on one low-priority core.

## Predictions before running

1. At u=1/4, L=6, E=6 the combined window bound certifies
   absolute error <=10^-6 by J=8 and <=10^-12 by J=11.
2. At u=1/16, L=12, E=0 the combined bound passes 1/360
   by J=4. At u=1 the J=5 test is unresolved at E=6,
   L=12, error 10^-6.
3. At u=1/4, L=12, B=4 the thermal bound passes 10^-6
   by J=10. At least one T cutoff improves on each
   separate estimate across the low-u grid.
4. The combined result beats the basic recursion for at
   least one window test with u<=1. At u=10^8 the
   basic recursion is unresolved throughout. The rotation
   test alone certifies 10^-6 by J=4095 at E=8, L=12.
5. At u=65536 and u=10^8, the combined W cutoff at
   E=8,L=12,10^-6 grows by a factor between 5 and 10.
   This is a weak-coupling cutoff test at fixed mesh.
