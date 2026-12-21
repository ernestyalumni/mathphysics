# N41 D0c physical cap-one coefficient diagnostic

After D0b exact algebraic fixture agreement, specialize
its unchanged full-three-rim spin tensor engine to
beta_t=beta_s=11949/5000 with rigorously rounded
central Wilson coefficients. This remains a cap-one
diagnostic at ten fixed inputs, not a full-spin
comparison or uniform row sign. No GPU, cap change,
or further acquisition is authorized. Freeze primary
and independent reader before the first run.

The primary script common_frame_three_rim_physical.py
imports the frozen D0b engine (26da06300) and its
unchanged D0a polynomial primitives (db0d46083). It
substitutes rational central coefficients in the
engine's central integration interface, and supplies
rigorous signed perturbation intervals separately.
No change to either contraction source.

## 1. Coefficient enclosure and immutable rounding

Let x=beta/2=11949/10000. For n=0,...,8 define

    t_(n,k)=x^(n+2k)/(k!(n+k+1)!),
    A_n=sum_(k=0,...,48) t_(n,k),
    B_n=A_n+t_(n,49)/(1-x^2/(50(51+n))).

The positive coefficient series lies between A_n
and B_n by the decreasing term ratios. For n>=1
the normalized coefficient c_n=I_(n+1)(beta)/I_1(beta)
belongs to [a_n,b_n]=[A_n/B_0,B_n/A_0].
Use exactly k=0,...,48 inclusive and first omitted
term k=49. Define

    ctilde_n=floor(10^20 a_n)/10^20, n>=1,
    ctilde_0=c_0=1.

The floor uses the lower endpoint, not the midpoint.
Require b_n-a_n<10^(-20) and
0<ctilde_n<=a_n<=b_n<=ctilde_n+2*10^(-20).
Call delta=2*10^(-20). Time and spatial coefficients
are identical at this isotropic point. Every central
frame integral in D0b uses degree at most eight, and
the common rotation always uses exact Haar
coefficients. The independent reader should
regenerate these enclosures and exact same
20-decimal rational grid by its factored positive
Bessel series, then use its own Cartesian D0b
implementation to produce the physical-rational
moment table.

## 2. Rigorous error from replacing the central laws

Define a signed probability-density perturbation of
the true positive normalized central law k by adding

    sum_(n=1,...,8) d_n (ctilde_n-c_n) chi_n,

where d_n=n+1. This mass-zero addition changes the
first eight Fourier coefficients to ctilde_n while
leaving all higher coefficients unchanged. Its L1
norm is at most delta sum_(n=1,...,8) d_n^2 <=285 delta,
using |chi_n|<=d_n. Thus the perturbed law has mass
one and L1 norm at most 1+285 delta, whether or not
it stays pointwise positive. No positivity of the
perturbed law is used. Because the spin degree of
all relevant products is <=8, its exact moments are
precisely the central matrix moments used by the
rational engine.

The cap-one rim kernel p_1(U)=1+2 c_1^2 chi_1(U)
agrees up to at most 8 delta with the rational
substitute, and both have supremum norm at most
five since 0<=c_1,ctilde_1<=1. In every raw moment
M,Z,U,V,U0,V0 there are at most six such rim factors
and at most eleven central probability factors:
Z can use six independent magnetic Y, four
nonshared radial frames, and a single shared frame.
The shared and independent two-replica moments
use no more, even with the common Haar rotation
(which is not perturbed). First telescope the six
rim factors under true probability laws, and then
telescope the replacement of up to eleven
central probability densities, bounding the
others by their L1 norms. Every raw moment has
uniform exact absolute difference at most

    epsilon = 6*8*delta*5^5
                 +5^6*((1+285*delta)^11-1).

This is a rational bound strictly below 10^(-12).
The primary output reports its exact numerator
and denominator. Interval arithmetic in the
next section may use this common bound.

## 3. Ratios and registered diagnostic predictions

For each fixture use the raw approximations
Mtilde,Ztilde,Utilde,Vtilde,U0tilde,V0tilde and
the common raw moment intervals approximation
+/- epsilon. Let Mlo=Mtilde-epsilon>0, Mhi=Mtilde+epsilon.
The denominator interval is [Mlo^2,Mhi^2].
Report exact rational interval enclosures of

    e_open=U/M^2-1, e_closed=U0/M^2-1,
    u=Z/M^2-1,
    w_total=1+(V-U-Z)/M^2,
    w_invariant=1+(V0-U0-Z)/M^2,
    t=(V-U)/M^2.

For the signed difference of three moments enlarge
the numerator by 3 epsilon, and for the two-moment
difference by 2 epsilon. Divide by the positive
denominator using the minimum and maximum of
endpoint quotients, then translate by +/-1 as
required. These intervals enclose the *physical
cap-one* quantities defined by those moment formulae.

A coarse mean lower is available without fitting:
at beta_t=beta_s, each rim factor integrated in
its Y chord at fixed frames has mean at least
1-4 c_1^3. The Y variables are independent per
rim in M, so M >= (1-4 c_1^3)^3 >1/8 since
c_1<.493 by the positive series; two-rim
fixtures obey an even stronger lower. The bound
using .493 has a strict margin over 1/8.
Thus the rational intervals can and should have
Mlo>1/8. Each true raw moment has absolute bound
2^6=64 because p_1 is bounded by two at this
coupling (c_1<.5) and at most six factors occur.
Dividing by M^2 with Mlo>1/8 bounds the
size of normalized interval widths well below
10^(-6): for a signed numerator with at most
three moments, width <=6 epsilon and magnitude
<=192 plus its perturbation, while the reciprocal
denominator variation is at most 4 epsilon/Mlo^3.
The exact computed intervals must each be narrower
than 10^(-6).

Predeclared predictions:

- All nine coefficient records satisfy the exact
  lower-grid and interval-width rules. c_1<.493.
- All moments are real, and the exact rational
  M,Z,U,V,U0,V0 values agree with the independent
  reader at all 60 keys.
- Rational, rational-conj, rational-swap full
  three-rim rows give identical raw moments.
- All ten mean intervals have positive lower
  endpoint greater than 1/8. The six normalized
  ratio intervals per row have width <10^(-6).
- No uniform row sign or e_closed/e_open target
  is predicted to pass. Small fixture values
  cannot decide the full-spin estimate.

## 4. Locked fixtures and acquisition

Use the exact same ten fixtures and ordering as
D0b-three-rim-cap1-registration.md section 2:
three two-rim regressions and seven full three-rim
rows, no additional cases. K=1 and regime key
physical. Moment order M,Z,U,V,U0,V0.
The three primary new CSVs are:

- COEFF_CSV: n,lower_num,lower_den,upper_num,upper_den,
  rounded_num,rounded_den for n=0,...,8.
- RAW_CSV: K,regime,subset,fixture,moment,numerator,denominator.
  Sixty rows plus header, reduced fractions.
- RATIO_CSV: K,regime,subset,fixture,quantity,lower_num,lower_den,
  upper_num,upper_den. Eight ordered quantities per
  fixture: M,M2,e_open,e_closed,u,w_total,w_invariant,t.

The independent code should generate the exact same
rounded coefficient and raw-moment key values using
its different algebra implementation before opening
the primary table. Its interval reducer can check the
fixed error formula and normalized intervals separately.

Command:
python3 -B common_frame_three_rim_physical.py COEFF_CSV RAW_CSV RATIO_CSV

One niced CPU, 300-second wall limit, 512 MiB virtual
address limit, same for independent reader. Fresh
ym-mon sample and private machine claim/release
before and after. Preserve partial table or failure on
timeout; do not retry without separate registration.
No GPU or cap extension. Only one physical-rational
cap-one acquisition.

## 5. Primary result

Primary 088015385, independent Cartesian reader 5f9df76be,
and third local-family-assisted coefficient checker
f7ff83566 were frozen first. One registered primary run
exited zero with 74/74 internal controls. Elapsed 12.53 s,
maximum resident 20256 KiB. CPU released, no GPU.
No retry or source change.

Exact primary tables (preserved byte-for-byte):
- D0c-coefficients-primary.csv, nine rows, 16772 bytes,
  SHA-256 004bf076ca7a9ee851ae30eae41a0337df189a04eaf5626270df25c9e987220a.
- D0c-primary.csv, 60 raw rows, 43878 bytes,
  SHA-256 4fb87f758c7643d817e7524409d33a5882e9d3e1913bed38870df4e6270dddc7.
- D0c-ratios-primary.csv, 80 exact interval rows, 139415 bytes,
  SHA-256 aad085958d3255be2d73c249522b0235a3f2c90762a8c6179ba480c8104f22ef.

The coefficient error proof and all denominator and
width checks passed. The common raw error allowance
from section 2 is less than 9.827e-13. The normalized
interval widths are all less than 9.78e-12 (compare
the exact table differences to this bound). No full
spin accuracy or row sign is inferred from these
cap-one physical coefficient diagnostics. Independent
coefficient and moment comparisons pending.

## 6. Independent result

Independent directed Cartesian result 3eb908fdc (frozen
source 5f9df76be) matched all nine coefficient rows,
60 raw moment rows and 80 normalized interval rows
byte-for-byte, with the same three seals reported above.
Its complete exact coefficient and moment controls passed.
The third local-family-assisted coefficient-only replay
351e64968 independently matched all nine rounded values
and its enclosures intersected the primary intervals.
Two moment implementations are of the same Codex family;
the local third reader is a separate coefficient check
only. Both CPU slots released. No physical full-spin or
uniform row sign is inferred.
