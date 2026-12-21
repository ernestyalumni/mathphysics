# YM-N41D1: uniform small rational-coefficient charge at cap five

## Result

At the fixed equal coupling beta=11949/5000, through rim cap
K<=5, lower-grid rational Bessel approximants with coefficient
error delta<=2*10^-20 suffice with a uniform raw-moment charge
below 2*10^-14 for a single three-rim corner and below
2*10^-11 for a direct two-corner, six-rim moment. This replaces
the conservative index-term estimate B_K*(18 delta_alpha+
6 delta_beta) of D1 section 4.3 for these particular physical
coefficients and cap range. It can materially reduce denominator
clearing and the CRT prime count. The exact omitted-rim error,
uniform signed row cover, and continuum limits remain separate.
Paper derivation; source review pending, no numerical run.

## 1. Uniform polynomial bound and perturbation

Write d_n=n+1 and alpha_n=I_(n+1)(beta)/I_1(beta).
The earlier N41 positive series bound gives alpha_1<1/2,
alpha_2<.18, alpha_3<.05, and for n>=4
alpha_n <= (6/5)^n/(n+1)!. For every K, the rim density
polynomial

    p_K(X) = sum_(0<=n<=K) d_n alpha_n^2 chi_n(X)

therefore satisfies
    |p_K| <= sum_n d_n^2 alpha_n^2
    < 1 + 1 + .2916 + .04 + .008
    < 5/2 = P.

Indeed the tail from n=4 is no larger than
((6/5)^8/(4!)^2)/(1-(6/5)^2/25) < .008.
Use lower-grid approximants 0<=a_n<=alpha_n, a_0=1 and
alpha_n-a_n<=delta. Their rim polynomial also has sup norm at
most P. Since |chi_n|<=d_n, for K<=5,

    |p_K-ptilde_K|
     <= 2 delta sum_(1<=n<=K) d_n^2
     <= 180 delta = R.                                   (1)

The temporal and magnetic central laws are probability
measures with densities k(U)=sum_n d_n alpha_n chi_n(U).
For a group variable of total polynomial degree at most D,
alter its first D central coefficients to the rational ones
while leaving all higher coefficients unchanged. This creates
a signed density ktilde; no assumption of its positivity is
needed. Character orthonormality in Haar gives

    ||ktilde-k||_1 <= ||ktilde-k||_2
       = (sum_(n=1..D) d_n^2 (a_n-alpha_n)^2)^(1/2)
       <= delta sqrt(sum_(n=1..D) d_n^2).                  (2)

Any matrix coefficient of a tensor product of polynomial
degree D lies in irreducible representations of twice-spin
at most D. Thus integration against this signed perturbed
density gives exactly the rational-coefficient calculation
for all involved polynomials. Higher central coefficients
have no effect. Its L1 norm is bounded by one plus (2).
The Haar relative rotation is unchanged.

## 2. Single-corner uniform raw error

In the D0 one-corner moments, the shared g has degree at most
8K in the same-frame two-replica moment. Each nonshared frame
has degree at most 2K and each output Y at most 2K. For K<=5,
we may use D=40 for every perturbed density, with
sqrt(sum_(n=1..40) d_n^2)<155. The largest number of
independent non-Haar probability variables across the six
moments is eleven, attained by Z (one shared g, four
nonshared frames, six independent output chords). The other
second moments have at most two shared frames, four nonshared,
and three output variables, plus at most one exact Haar
rotation.

First replace at most six rim factors by their approximate
polynomials in the exact probability measure. Telescoping (1)
costs at most 6 R P^5. Next replace the independent probability
measures in the approximate-polynomial integral. Telescope
their product signed measures using (2), the original norms
one and modified norms at most 1+155 delta. The second cost
is at most P^6[(1+155 delta)^11-1]. Thus

    epsilon_1 = 6 R P^5 + P^6[(1+155 delta)^11-1].          (3)

Insert delta=2/10^20, P=5/2, R=180 delta. These are exact
rationals. The binomial theorem, or direct rational comparison,
gives epsilon_1<2/10^14. No assumption on a particular
ancestor is used; unitary character suprema are global.

## 3. Direct joined-corner raw error

The two full corners of N41 have six rim paths. For their joined
product the shared g has degree at most 8K in a single replica,
and 16K when the same g occurs across both replicas.
The common Haar rotation acts on all reference chords; it
stays exact. With K<=5 we use D=80, and
sqrt(sum_(n=1..80) d_n^2)<425. There are at most twelve rim
factors and at most 21 perturbed independent central variables
(one shared g, eight nonshared frames, twelve independent
magnetic chords in the mean-square combination). In the
ordinary second moment the output chords are shared across
replicas, so the variable count is smaller. The identical
telescoping calculation gives

    epsilon_2 = 12 R P^11 + P^12[(1+425 delta)^21-1]
              < 2/10^11.                                (4)

For the actual full-spin moments, the omitted-rim error from
the independent C0 character tail still has to be added.
Neither (3) nor (4) pays that tail. Similarly, theta/one-corner
mean normalization, signed subtractions, and uniform domain
coverage must be certified by their separate directed checks.

## Resume

The D0c floor-to-10^-20 grid can now be extended to indices
40 (single corner) or 80 (joined corners), retaining exact
positive Bessel lower/upper series and checking the stated
delta for every needed coefficient. Denominator clearing and
CRT range must still be frozen from the resulting rational
maps and input table before GPU acquisition. A single 20-digit
grid is enough for the physical central-coefficient error;
the size of the exact integer numerator bound affects the
CRT reconstruction budget independently.
