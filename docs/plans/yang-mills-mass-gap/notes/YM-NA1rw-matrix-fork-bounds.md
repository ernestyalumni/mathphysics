# YM-NA1rw. Matrix bounds on a fixed span of flowed observables

## Result

For a fixed finite vector of observables, the NA1r equilibrium-start
fork and exterior-only predictor identities extend to conditional
covariance in the Loewner order. In particular the expected
importance-weighted signed matrices bracket the exact block
energy matrix simultaneously in all real coefficient directions
of the chosen vector. A generalized eigenvalue comparison is
available on a fixed span with nonsingular outer covariance.
The six raw NA1 features at one flow time give a concrete
six-dimensional candidate for such a comparison. A separately
frozen matrix reduction can explore it, while an independently
registered future acquisition can evaluate fixed test directions.

## Labels

- **Derived, paper:** conditional covariance identities, Loewner
  ordering, fixed-span generalized eigenvalue consequences and
  deterministic observable range bounds.
- **Design only:** six-feature matrix reduction, signed gap,
  covariance rank policy, fixed-direction and eigenvalue diagnostics,
  and exact validation fixtures.
- **Scope:** finite Wilson proxy, chosen vector of square-integrable
  observables, exact equilibrium outer law and, for the lower
  identity, conditional invariance. No data reduction or new
  acquisition for these matrix quantities has been performed.

## 1. Conditional covariance identities

The scalar starting point is the NA1r note
`YM-NA1r-forked-energy-bounds.md` at
a7d2b946419f39d0274003f02f9ed3e309d693d8. For a fixed
cube and window geometry, let b be the exterior and
X have the conditional equilibrium law pi_b. Fix an
observable vector f(X,b) in real d-dimensional space
with finite conditional second moments.

Write its conditional mean and covariance as

    m(b) = E[f(X,b) | b],
    Sigma(b) = E[(f(X,b)-m(b))(f(X,b)-m(b))^T | b].

For real symmetric matrices A and B, A <=_L B means
v^T A v <= v^T B v for every real v. All matrix
expectations below are entrywise. For a matrix M,
sym(M)=(M+M^T)/2.

### 1.1 Equilibrium-start forks

Let F1,F2 be the two vector-valued measurements after
t composites from the same X, drawn independently
conditional on (X,b), with the same conditional kernel
K_b^t. Define

    h(X,b) = E[F1 | X,b] = K_b^t f(X,b),
    C(X,b) = Cov(F1 | X,b).

Given X,b the mixed moment equals h h^T, so

    E[(F1-F2)(F1-F2)^T/2 | X,b]
        = E[F1 F1^T | X,b] - h h^T
        = C(X,b).                                            (1)

Averaging (1) over X conditional on b defines the lower
matrix

    L_t(b) = E[(F1-F2)(F1-F2)^T/2 | b].

If K_b^t preserves pi_b, the conditional marginal of
F1 at b is the same as that of f(X,b). The law of
total covariance gives

    Sigma(b) = E[C(X,b) | b] + Cov(h(X,b) | b),

and therefore

    L_t(b) = Sigma(b) - Cov(h(X,b) | b) <=_L Sigma(b).        (2)

Covariance matrices are positive semidefinite.
This calculation requires conditional invariance and
independent fork noise; it does not require the update
composition to be reversible or positive as an L2
operator.

### 1.2 Exterior-only predictors

Let G1,G2 be predictor vectors, independent and identically
distributed given b, and jointly independent of X given b.
For example, both are initialized by the deterministic cube
identity reset and updated with separate Philox streams.
Set a_t(b)=E[G1 | b]. Conditional independence gives

    E[(f-G1)(f-G2)^T | b]
      = E[f f^T | b] - m a_t^T - a_t m^T + a_t a_t^T
      = Sigma(b) + (m-a_t)(m-a_t)^T.                           (3)

The expectation in (3) is symmetric. Use the symmetric signed
sample matrix

    U_sample = sym[(f-G1)(f-G2)^T].

Consequently

    U_t(b) = E[U_sample | b]
           = Sigma(b)+(m-a_t)(m-a_t)^T >=_L Sigma(b).         (4)

The predictor distribution need not preserve pi_b or be
equilibrated. If the two predictors share a random
exterior-only initializer, condition also on it and
average the residual matrix in (4), provided the
conditional independence hypotheses continue to hold.

For a single sample, U_sample can be indefinite. The
expectation in (4), rather than the individual product,
is positive semidefinite. Symmetrization keeps every
directional quadratic form equal to the scalar signed
product. Clipping negative samples, entries, or eigenvalues
would change the estimator.

### 1.3 Gap

Combine (2) and (4) at the same exterior:

    G_t(b) = U_t(b) - L_t(b)
           = (m-a_t)(m-a_t)^T + Cov(h(X,b) | b) >=_L 0.      (5)

For fixed b this separates exterior conditional-mean
prediction error from retained equilibrium initial-state
variance. As matrices,

    0 <=_L Sigma-L_t <=_L G_t,
    0 <=_L U_t-Sigma <=_L G_t.                                (6)

For every fixed real v, the quadratic forms of (2),
(4), and (5) reproduce the scalar identities for
u_v=v^T f. Equation (6) is a single exact expectation
claim on the whole finite span, stronger than testing
only its coordinate axes. It still concerns the chosen
vector f.

## 2. Importance weighting and the outer covariance pencil

Fix the NA1 open window and test features f. The positive
cube proposal q(z) depends on the specified geometry and
not the original interior. For each geometry and exterior
condition, apply the preceding identities. Average over
outer equilibrium, window translate, and the cube draw
with weight w(z)=1/(n^4 q(z)). Define

    E = n^(-4) sum_z E[Cov(f | B_z)],
    L = E_{outer,z}[w(z) L_sample],
    U = E_{outer,z}[w(z) U_sample],
    G = U - L.

The matrix sampler weights are positive and the proposal
is normalized, so the Loewner order is preserved:

    0 <=_L L <=_L E <=_L U,       G >=_L 0.                    (7)

Cube corners outside the window support have zero exact
energy, under the same geometry convention as NA1.
The full cube must be reset before constructing the
exterior-only predictor, including sites outside the flow
window. The proposed multivariate reduction uses the
already calibrated fork construction unchanged.

Let Gamma=Cov_outer(f) be the population outer covariance
of the vector at the original window. For any v with
v^T Gamma v>0,

    R_A(v) = (v^T A v)/(v^T Gamma v), A=L,E,U,G.

In particular R_L(v) <= R_E(v) <= R_U(v). If Gamma is
positive definite on a fixed coefficient span S, choose
an orthonormal basis Q for S, set Gamma_S=Q^T Gamma Q, and
define its whitened symmetric matrix pencil

    A_white = Gamma_S^(-1/2) (Q^T A Q) Gamma_S^(-1/2).

The congruence preserves Loewner order, since for all y
the associated quadratic form is that of A at
v=Q Gamma_S^(-1/2)y. Thus for ordered eigenvalues
lambda_1<=...<=lambda_r (using the same Gamma_S and Q),

    lambda_k(L,Gamma) <= lambda_k(E,Gamma)
                     <= lambda_k(U,Gamma),  k=1,...,r.       (8)

This is the usual variational min-max statement for
symmetric matrices after congruence. It bounds the
extremal Rayleigh ratios of the chosen observable span.
It does not extend that span to all functions of the
gauge field.

A uniform relative bracket-width condition on S can be
written as the matrix inequality

    G <=_L delta L,   delta>0,                               (9)

interpreted after restriction to S. Since E lies between
L and U, (9) gives E<=_L (1+delta)L and U<=_L (1+delta)L.
For each v with v^T L v>0 the gap is at most delta times
the lower energy. If L is positive definite on S, (9)
is equivalent to

    lambda_max(L_S^(-1/2) G_S L_S^(-1/2)) <= delta.

If L_S has a kernel, use the quadratic form condition
(9) directly, including kernel and mixed directions.
The inverse square root expression is available only on
a subspace with positive L. The fixed-span condition
is an exact population relation; its empirical matrix
analogue needs separate error assessment.

If the population Gamma is singular, R_A is defined
only on directions of positive outer variance. On
ker(Gamma), f_v is conditionally constant almost surely
under the outer law, so the exact energy and the invariant
lower matrix have zero quadratic forms there. The
upper predictor may retain a mean discrepancy for such a
direction in a general model. Choose a fixed complement
or range restriction for a well-defined positive metric,
rather than dividing by zero. No assertion that a
sample covariance nullspace identifies a population
nullspace is made.

## 3. Bounded fixed test directions

Take the six components already written at a single NA1
flow time:

    f = (center, broad, half_wave_0, half_wave_1,
         half_wave_2, half_wave_3)^T.

At each window site x and exact normalized group link,
e(x) is a sum of P(x) plaquette energies, with
0 <= e(x) <= 2P(x) <= 12. P(x) counts direction pairs
whose complete plaquette lies in the open window. Each
component is f_j=sum_x w_j(x)e(x) with the registered
real spatial weight, possibly signed for a half wave.

Given a real coefficient vector v, define
a_v(x)=sum_j v_j w_j(x). Then

    ell_v = sum_x 2P(x) min(a_v(x),0),
    r_v   = sum_x 2P(x) max(a_v(x),0),

and ell_v <= v^T f <= r_v. Its width is

    R_v^range = r_v-ell_v = sum_x 2P(x)|a_v(x)|.              (10)

If R_v^range>0, the affine observable
u_v=(v^T f-ell_v)/R_v^range lies in [0,1].
The same transform is applied to all five copies, and
the energy and variance each scale by the square of
1/R_v^range, leaving the Rayleigh ratio invariant.
Take unit Euclidean coefficient vectors when comparing
directions, which prevents arbitrary unbounded scaling;
since |w_j(x)|<=1, a universal width bound is
12 W^4 sqrt(d). Constant directions with R_v^range=0
are discarded as zero-width linear functions.

For normalized bounded u_v, a lower sample has
absolute value <= w/2, an upper sample <= w in absolute
value, and the signed gap <= 3w/2 in absolute value.
Here q_min>0 on the finite proposal support. A probabilistic
confidence theorem would require additional outer sampling
and arithmetic assumptions. The proposed reduction does
not import such a theorem from these deterministic
ranges.

The preregistered finite direction set for a matrix replay is

- e_i for i=0,...,5;
- (e_i+e_j)/sqrt(2) and (e_i-e_j)/sqrt(2) for i<j.

The 36 directions are fixed in component coordinates.
Their purpose is to check the scalar directional
reductions, including mixed terms in both signs. For
any symmetric matrix A,

    d_+^T A d_+ - d_-^T A d_- = 2 A_ij.

Any further eigenvector-selected direction is data-dependent.
A nonlinear threshold or ramp of a linear combination
needs its own scalar reduction; it is not covered by the
matrix pencil of linear features.

## 4. Exact proposed raw reduction

### 4.1 Candidate sealed input and status

A prospective offline replay may use the sealed
NA1rv confirmation at
248f1046601c1cfed0add0d27007c8731ba4a2ed, raw SHA-256
02048a9ead49ee0228db8e9f9a28c654bc9de45c17084c77157ede39b869ac8d.
It contains one flow level at step 5 and six raw components.
No new acquisition is needed to explore their cross moments.
Its scalar broad result and coordinate diagnostics are already
known. Cross terms and matrix-selected directions would be
post-acquisition exploratory outputs. No matrix results have
been calculated in drafting this note.

A future acquisition aimed at any data-selected direction
must freeze that direction (or use an independent training
sample and then freeze the selected coefficients), the test
mapping, and decision rule before new evaluation data.
The confirmation samples remain separate from any future
evaluation, and the old scalar confirmation status remains
as originally registered.

### 4.2 Per-configuration aggregation

Use the exact NA1r v1 raw schema and strict parsing of headers,
configuration identifiers, cube draw order, four labels,
replica, corner, q and w, including duplicate corners. Use
each observed vector O_i once.

For cube j of configuration i set

    a_ij = F1_ij - F2_ij,
    b_ij = O_i - G1_ij,
    c_ij = O_i - G2_ij,
    d_ij = O_i - F1_ij,
    e_ij = O_i - F2_ij.

For each i, with C declared cube draws, compute

    L_i = (1/C) sum_j (w_ij/2) a_ij a_ij^T,
    U_i = (1/C) sum_j (w_ij/2) (b_ij c_ij^T+c_ij b_ij^T),
    G_i = U_i-L_i,
    D_i = (1/C) sum_j (w_ij/4) (d_ij d_ij^T+e_ij e_ij^T).

D is the symmetrized old-redraw diagnostic, not an
expectation upper bound. Use signed sums (including
negative off-diagonal entries and U directional values).
Each draw j contributes, even when two corners coincide.
Average the matrices over configuration i with equal
weight 1/N. Retain G as the paired per-configuration
matrix for all gap errors. An independently implemented
pairing can recompute G_ij as the signed difference
U_ij-L_ij to test agreement.

At the same outer configurations form the centered
sample covariance

    Obar = (1/N) sum_i O_i,
    Gamma_hat = (1/(N-1)) sum_i (O_i-Obar)(O_i-Obar)^T.

Do not give each O_i weight C or four because the
draws and labels share it. Use the centered covariance,
not E[O O^T], in the denominator. The divisor N-1 is
the existing finite-sample convention. The empirical
outer Markov chain can be correlated, and this estimate
is not a proof of its population equilibrium covariance.

The proposed numerical implementation sums the symmetric upper
triangle and mirrors it exactly; it retains signed terms.
Report the full matrices L,U,G,D,Gamma_hat in raw
component units. Check every diagonal and fixed-axis
ratio and error against the frozen scalar replay, with
the same 1e-9 scaled tolerance and exact undefined-field
agreement. The 30 mixed directions provide direct scalar
quadratic-form checks independent of matrix spectral
routines. A reduced ratio and its error are undefined
when the observed directional variance is zero.

### 4.3 Block uncertainty

Use the registered 25 contiguous delete-block jackknife
on outer configurations, block(i)=floor(25*i/N); require
N>=25. In the relevant sealed confirmation N=1775 and
each block contains 71 configurations. For each deleted
block b, re-average L_i,U_i,G_i,D_i and recompute Obar
and the centered sample covariance on kept configurations
with the recomputed kept-count divisor (N_kept-1).
For any scalar statistic T, its empirical SE is

    sqrt[(24/25) sum_b (T_{(-b)} - mean_b T_{(-b)})^2].

Compute these errors for each independent matrix entry,
each fixed-direction numerator, observed directional
variance and ratio, and the paired gap. Recompute the
entire ratio with the delete-block covariance each time.
No ratios are obtained by averaging per-cube ratios,
and no gap error is obtained by adding independent
upper/lower errors. A signed numerator or a signed
eigenvalue remains signed throughout. If the full statistic
or any replicate is undefined, carry that undefined status
to the associated error; never drop a replicate silently.

### 4.4 Rank and spectral diagnostics

Compute eigenvalues of Gamma_hat with a symmetric
eigensolver. Fix the numerical relative rank threshold
tau=1e-10 before replay: if the largest eigenvalue is
positive, retain eigenvalues strictly above tau times
that largest eigenvalue. If all eigenvalues are zero,
report no positive covariance metric. A negative covariance
eigenvalue below -tau times the largest positive eigenvalue
is a numeric/data failure, after verifying the centered
covariance calculation. Tiny eigenvalues of either sign
below the retention threshold are treated as unresolved
directions of this metric. Report the full spectrum,
threshold, retained rank, and condition number. The rank
threshold is a numerical convention, not a certificate of a
true nullspace. It applies only to the covariance metric.

If Gamma_hat is full rank on the fixed six-dimensional
span, evaluate the whitened symmetric matrices jointly
using this same metric. Use the symmetric positive square
root inverse, not a nonsymmetric inverse product.
Report ordered eigenvalues of the four pencils (L,U,G,D)
and of M_delta=delta L-G at fixed delta=0.10. Retain any
negative U, G, or M_delta eigenvalues. There is no
projection to a positive cone. Check that the covariance
whitening gives the identity within maximum absolute entry
error 1e-6. If this check fails, retain the raw covariance
and pencil failure, without changing the tolerance. For an empirical L that is positive definite,
one may additionally report the largest eigenvalue of
the (G,L) pencil as a descriptive width. If L lacks
positive definiteness, report that additional diagnostic
undefined, rather than replacing its null directions.

If sample covariance is rank deficient, report a clearly
labeled exploratory range-restricted pencil using the
retained full-sample covariance basis Q. This basis
depends on the sample; it is held fixed in delete-block
replicates so all spectra use the same subspace. Recompute
the reduced covariance of each replicate. If it is not
positive definite at the fixed relative tolerance in that
subspace, mark affected spectral errors undefined. The
fixed coefficient-direction scalars remain separately
reportable where their variances are positive. A future
confirmatory full-span comparison requires a fixed
predeclared subspace and positive-definite covariance metric.

For each delete-block replicate, recompute the same
whitened pencil and obtain sorted eigenvalues. Report
jackknife errors of each ordered eigenvalue with the
same sorted index. Near degeneracies eigenvector direction
and eigenvalue jackknife behavior can be unstable; report
spectral multiplicity/conditioning diagnostics and avoid
identifying individual eigenvectors through crossings.
Do not compare independent implementations' individual
eigenvector coordinates, since signs and bases in
degenerate eigenspaces are arbitrary. Compare symmetric
matrix entries, eigenvalues, and same-metric quadratic
form reconstructions.

The analog of the population uniform narrowness condition
is to inspect the empirical minimum eigenvalues of the
(L,Gamma_hat) and (0.10 L-G,Gamma_hat) pencils. An empirical
three-error margin on these two minimum eigenvalues can
be quoted as a diagnostic, paired with the signed minimum
gap eigenvalue. These are nonlinear extrema of sample
matrices. Their jackknife errors do not establish
simultaneous statistical coverage or rigorous matrix
ordering at the population level. Likewise, individual
fixed-direction empirical comparisons do not deliver an
exact all-directions statement.

## 5. Prospective exact fixtures and frozen replay contract

Before any candidate raw matrix replay, freeze a primary
and an independently authored full-schema implementation.
Both must run the following small known answers before
any confirmation cross moments are read.

### A. Exact finite state vector law

Let B be trivial, X uniform on the four vectors
(1,0),(-1,0),(0,1),(0,-1), and f(X)=X.
With probability 1/2 keep X and otherwise redraw
uniformly. Then

    Sigma = I/2, h(X)=X/2,  L = (3/8) I.

From a deterministic exterior-only start (1,0), the
predictor's mean is (1/2,0), giving

    U = diag(3/4,1/2), G=diag(3/8,1/8).

Enumerate all five states with exact rational
probabilities for the same expectation, then apply the
orthogonal matrix Q with columns (3/5,4/5) and
(-4/5,3/5). In the rotated coordinates the expected
upper and gap are

    U' = [[59/100,3/25],[3/25,33/50]],
    G' = [[43/200,3/25],[3/25,57/200]].

These have nonzero mixed moments. The lower remains
3I/8. The rotated directional scalar and matrix
computations must agree. The exact population
generalized spectra with Gamma=I/2 are
L=(3/4,3/4), E=(1,1), U=(1,3/2),
G=(1/4,3/4).

### B. Signed matrix control

For the upper sample differences a=(1,0), b=(0,1)
at weight one, sym(a b^T) is

    [[0,1/2],[1/2,0]],

with eigenvalues -1/2,+1/2. Its quadratic form at
(1,-1)/sqrt(2) is the signed scalar product -1/2.
Retain this negative value and both eigenvalues exactly.

### C. Centered covariance and rank control

For observations (1,2),(2,4),(3,6), the centered covariance
with sample divisor N-1 is

    [[1,2],[2,4]],

with eigenvalues 0,5. A rank-deficient pencil may only
use a positive metric on the retained line. For an
identical observation repeated at all configurations,
Gamma_hat is zero and ratios are undefined. These are
algebraic covariance controls, separate from the
N>=25 block-error replay.

### D. Weight and directional identities

Use a two-cube signed arithmetic fixture (NA1rp
registration fixture 4) as a one-dimensional matrix
specialization. It must give per-configuration
L=9/4, U=-1, G=-13/4, D=5/8. The following explicit two-dimensional embedding fixes the
mixed terms before execution:

    O=(2,1).
    Cube 1: w=2, F1=(1,3), F2=(3,0), G1=(1,2), G2=(4,-1).
    Cube 2: w=1, F1=(1,1), F2=(2,3), G1=(0,1), G2=(1,0).

The expected per-configuration matrices are

    L=[[9/4,-5/2],[-5/2,11/2]],
    U=[[-1,5/2],[5/2,-2]],
    G=[[-13/4,5],[5,-15/2]],
    D=[[5/8,-3/4],[-3/4,7/4]].

The first diagonal recovers the scalar fixture.
For d_+=(1,1)/sqrt(2) and d_-=(1,-1)/sqrt(2), the
(L,U,G,D) quadratic forms must respectively give

    d_+: (11/8, 1, -3/8, 7/16),
    d_-: (51/8, -4, -83/8, 31/16).

Verify their polarization identities and recompute these
scalar terms directly from projected O,F1,F2,G1,G2.

### E. Replay schema and numerical agreement

A proposed JSON containing:

- input SHA-256, exact raw header, selected level and
  ordered component labels, configuration and cube counts;
- full symmetric L,U,G,D,Gamma matrices, matrix-entry
  SEs and outer mean vector;
- the 36 fixed directions, coefficients, theoretical range
  bounds, L,U,G,D, directional covariance, ratios and SEs;
- covariance spectrum, relative threshold, retained rank
  and condition number, full-span or exploratory
  range-restricted indicator;
- sorted pencil spectra of L,U,G,D and 0.10L-G, 25-block
  SEs and diagnostic flags (including explicit undefined
  fields).

Require exact raw validation, metadata, null agreement,
matrix symmetry, and equality of every scalar axis
diagnostic to the existing frozen scalar reducer within
a 1e-9 scaled tolerance. Compare matrix entries, fixed
direction estimates/errors, and spectra at the same
tolerance on stable full-rank or fixed range-restricted
metrics. For the two independent sources, independently
form mixed-direction products and use different symmetric
eigensolver/evaluation code where feasible. If rank
classification or spectral diagnostics disagree, retain
both and investigate; do not tune tolerances on the
observed results.

This design freezes the quantities and tests, but does
not implement or execute either reader. The matrix
replay can be registered as exploratory on the already
sealed confirmation once both independent implementations
are frozen. Direction selection for a fresh physical
evaluation requires a separate pre-data design.

## Not done / not checked

No matrix cross terms or spectra of the confirmation
raw data were read or computed. The matrix extension is
a conditional mathematical derivation awaiting independent
review. Finite outer thermalization, float arithmetic,
conditional transition invariance and empirical error
coverage are unquantified. The existing scalar confirmation
remains its own empirical result. There is no arbitrary
observable, spectral theorem for the full field law,
native-law, continuum, statement (N), or mass-gap claim.

## Resume here

Review the matrix identities and fixture predictions.
If an exploratory replay is desired, independently
implement and freeze both readers and exact validation
fixtures before any vector result. For a later physical
test, fix the span and any selected directions independently
of its fresh acquisition. Keep the original scalar
confirmation and prospective matrix outputs distinct.
