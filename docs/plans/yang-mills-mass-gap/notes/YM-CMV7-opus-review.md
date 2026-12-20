# YM-CMV7 — Independent cross-family review of the energy split, CMV7a and CMV7b

Reviewer: Claude Opus 5.5 session `claude-opus55-r552rev` (different model family from the authors).
Reviewed tips: CMV7 energy split 4e1545e51; corrected CMV7a 6376a4be0 (same branch line, which also
contains CMV7b 43bbf9b69 and CMV7c 8b47277d1). Dependencies opened at their cited pins: R552ayr2
57f883515, LEM8za cc04f83db, CMV6, CMV6a and CMV6b on the same line, R552be and R552ai on master
365c97ce9. The labels below follow README §"Truth standard"; "verified" here means checked line by
line by this reviewer, which together with the authors' derivation makes two model families.

## 1. Verdicts

| Item | Verdict |
|---|---|
| CMV7 energy split, 4e1545e51 (equations (1)–(6)) | **ACCEPT** as a conditional abstract lemma. Two optional improvements (Section 6). |
| CMV7a, 6376a4be0 (conditional UV synthesis) | **ACCEPT WITH CHANGES.** The bookkeeping and rates are consistent with the cited statements; five changes C1–C5, none of which reverses a conclusion. One cited theorem (LEM8za) is used in a geometry it does not state (C1). |
| CMV7b, 43bbf9b69, Sections 1–3 (difference localization on partial windows, reverse step) | **ACCEPT.** |
| CMV7b Section 4 (one-sided slab reflection prediction at the root) | **ACCEPT, conditional on R552be (1)**, whose reflection covariance of the native channel is a source claim not checked here. |

No counterexample to any stated inequality was found. The decisive points are: the exact cancellation
of the aligned posterior energy in CMV7 (4)–(6), which I rederived; the fact that every TV defect in
CMV7 (1), CMV6 (2) and CMV7b (1)–(2) is an averaged conditional TV of the actual finite-window law,
so that data processing and the trial transfer apply; and the absence of any step that treats a fixed
earlier defect as vanishing. The combined statement is a **weak** block Poincaré inequality with a
global-range defect. It carries a genuine common coefficient min(omega_p, omega_c)/prod(a) only if
the root inequality supplies omega_c, and its defect vanishes only along root openings tending to
infinity. The root (infrared) inequality is not proved anywhere in this chain.

## 2. CMV7 (4e1545e51): the single-update split

**(1), verified.** Write h = E[f|A,B,C], g = E[f|A,C], Q = P_C P_{A|C} P_{B|C}, f in [0,O].

- E|g - g_Q| <= O delta: g - g_Q = ∫h(A,b,C)[P(db|A,C) - P(db|C)], and since P and Q share the
  (A,C) marginal, E_{AC} TV(P_{B|AC}, P_{B|C}) = TV(P,Q) exactly. Verified.
- Loss comparison 2 O^2 delta for the integrated variance given C: |(g-m)^2 - (g_Q-m)^2| <=
  2O|g - g_Q| for m in [0,O]. Verified.
- E_Q Var_Q(g_Q|C) <= E_Q Var_Q(h|B,C): Jensen in the A-fluctuation, which needs exactly the
  product structure of Q given C. Verified.
- Change of law Q -> P for a [0,O^2]-valued loss: O^2 delta. Verified.
- Total variance: E Var(h|B,C) = E Var(f|B,C) - E Var(f|A,B,C) <= E Var(f|B) - E Var(f|B,Y).
  Verified.

The constant 3 can be lowered to 2 by the projection argument CMV6 (2): with P = E[.|A,C],
Q = E[.|B,C] in L^2 given C, nonnegativity of ||h - Ph - Qh||^2 gives ||Ph||^2 <= ||h - Qh||^2 +
2<Ph,Qh>, and |<Ph,Qh>| <= O^2 E TV. This is an optional sharpening, not a correction.

**Independently computed (CMV7-X1, registered at 9d2a64518 before running).** Exact i128 rational
evaluation on 800,000 finite joint laws (200,000 random dense or sparse, 600,000 hill-climbing steps
maximizing the defect ratio):

    total cases=800000 identity_fail=0 max_kappa1=1/2 max_kappa2=0.500000 over2=0 over3=0
    verdict: PASS (no violation of CMV7 (1))

Command: `nice -n 19 taskset -c 0 ./target/release/examples/ym_cmv7r_split_check` (release build,
`ulimit -v 500000`, 15 s). The total-variance identity held exactly in every case, and the largest
defect ratio found was exactly 1/2, attained when f depends on B only and A is a binary noisy copy of
B given C. The prediction (ratio at most 2) holds. With binary A and B, the ratio
Var(E[f(B)|A])/(O^2 TV(P_AB, P_A P_B)) equals |P(B=1|A=1) - P(B=1|A=0)|/2, which explains the value 1/2.
Larger alphabets were not searched.

**(2)–(4), verified.** With x(y,q) = L(y - b) + q - d_0, the pairs (y,q) enumerate fine bases once
when the fine torus side is L times the coarse side. Then
v^-4 L^-4 sum_{q,y} E Var(f|F_{Lambda minus V_x(y,q)}) = (u/(Lv))^4 E_f = a E_f, and the posterior
sum is a P_q by definition (2). Also 0 <= E_q P_q <= E_f follows from u^-4 = L^-4 (v+2b)^-4.
Terms with W_y outside Omega are correctly treated as nonnegative.

**(5)–(6), verified.** Dividing (5) by a, adding (3), averaging over q and inserting (4) cancels
E_q P_q exactly, and Var(f) = E Var(f|Y^q) + Var(g_q) gives
omega_new = min(omega_p, omega_c/a), eta_new = eta_p + (eta_c + 3 Delta)/a. Iterating from a root
stage k_0 to a stage n gives omega_n >= min(omega_p, omega_{c,k_0}) / prod_i a_i, because every
a_i >= 1, and eta_n <= eta_{c,k_0} + sum_i (eta_{p,i} + 3 Delta_i).

**Implicit hypotheses of CMV7 that should be stated.**

- The stage-(i+1) law is invariant under translations of its own lattice by every q in
  {0,...,L-1}^4, and the native channel is covariant under them, so that Y^q has the law of Y.
  This holds inductively if the bare law is translation invariant and every channel is covariant
  under translations of its input lattice. It is a source property, not checked here.
- Inequality (3) is needed for every q, i.e. uniformly in the position of the window relative to
  the coarse grid; CMV7a provides it by translation of the whole argument.
- Inequality (5) is needed for every bounded invariant test of the coarse marginal of Omega. CMV7b
  replaces this by the difference class.

## 3. CMV7a (6376a4be0): the conditional UV synthesis

### 3.1 Use of R552ayr2 at 57f883515 (checked against the cited note)

- Raised threshold z_R = P^(3/4)/sqrt(b_0) and the gate u_g, delta <= P^{o(1)} z_in with fine chords
  at most delta + 4u_g < z_R: matches R552ayr2 Section 1. The polylogarithmic factor 5200 r_source^2
  is P^{o(1)} because (log b_0)^C = exp(C log log b_0) and P = exp((log log b_0)^2). Verified.
- Read buffer (d_ref, kept radius, native h_1 with both endpoint frames, CM7 axial-gauge/IMS boxes):
  CMV7a Section 1 lists exactly the items of R552ayr2 Section 1 and LEM8za Section 2. Verified.
- Trial with the actual exterior-collar mixture: R552ayr2 Section 2 defines
  tilde_lambda = nu_{C_I} gamma_R(.|C_I) and proves TV <= C (w_f + 2 d_ref)^2 sqrt(b_k) by packing,
  the KL chain rule and Pinsker. I rederived the chain (2) of R552ayr2: KL(nu||gamma_R) <= 2 M b_k,
  the product of kernels given U, and convexity in the first argument. Verified. This is a whole
  finite-window TV, as LEM8za requires of epsilon_a; it is not a specific-entropy statement.
- CMV7a writes the local envelope as Delta + 2 a_floor + K exp(-P^(2/3) m_*); R552ayr2 has
  K_R exp(-P m_*). The CMV7a form is weaker, hence safe.
- Lateral common pins in the bisection (R552ayr2 Section 4): a rough fixed pin falsifies the tested
  good event and is charged under the completed actual marginal; on a true event an affected fixed
  tag is an unused uniform tag. CMV7a Section 3 uses exactly this. Verified as a use; the source fact
  that the good-branch tag mass is uniform and its prediction tag-independent is not checked here.

### 3.2 Use of LEM8za at cc04f83db (checked against the cited note)

- Convex comparison epsilon_c (LEM8za (2)): with ell = ceil exp(C_ell P^(1/3)) and
  mu >= c/(log b_0)^23 = c exp(-23 sqrt(log P)), the exponent mu L ell exceeds P eventually, and the
  prefactor C (L ell)^4 u M/sqrt(lambda_good) is exp(O(P^(1/3))) times a power of beta. So
  epsilon_c <= exp(-P) eventually. Verified.
- Joint witness rate (LEM8za (5)): the witness count has logarithm O(P^(1/3)), so
  r_beta >= P^(2/3) eventually (CMV7a (2)). Verified as arithmetic; the R552aw rates themselves are
  not checked.
- Path length m >= c b/ell = c C_b (1+s)^2, so the crossing error is at most
  (number of start tiles)(2 D_0)^m exp(-c P^(2/3) m) + C epsilon_a, which is CMV7a (3) when the number
  of start tiles is exp(O(s)). Verified.
- **C1 (change).** LEM8za (1) is proved for an *inner* protected target, infection starting from the
  exterior of an outer region, and an *output* target V; its start-tile factor is C(1+n/ell)^4.
  CMV7 Section 4 and CMV7a Section 4 use it for a *hidden* target B = Lambda minus V that is a cube
  complement, with infection from two sources (the changed cube W_y within Omega, and the unobserved
  exterior of Omega). I checked that the LEM8za mechanism carries over: the infected set may have two
  components; success means a common-good band around the whole infected set, whose middle strip is a
  separator; on success the conditional laws on the protected side coincide because every distinct
  observation and every noncommon constraint lies in the infected set; the protected hidden values are
  then coupled identically, which is simpler than an output target; a failure is a seed path of length
  at least c b/ell from one of exp(O(s)) start tiles on either boundary. I find no gap, but this is a
  new lemma, not the statement of LEM8za (1). CMV7 Section 4 calls the use "sufficient". (CMV7b
  Section 1, by contrast, protects an *inner* fine support with infection from outside Omega_0; that
  is the original LEM8za geometry with a hidden instead of an output target, and is covered.) The
  annular version should be stated once as a lemma and reviewed as such. A statement that I believe
  holds under the LEM8za hypotheses:

  *Lemma (two-source reveal).* Let I contain Omega with a collar of the full read radius, let W be
  the changed coarse region inside Omega, and let B be a set of hidden coordinates with tile distance
  at least m = ceil(c b/ell) from W and from the complement of Omega. Draw A, A' conditionally
  independent given the common observations C. Then the mean TV between the laws of B given (A, C)
  and given (A', C) is at most C epsilon_a + C N_0 (2 D_0)^m exp[-c min(r_beta, log(1/epsilon_c)) m],
  where N_0 counts the tiles adjacent to the boundary of W or of Omega. Proof: LEM8za Sections 3–4
  with initial infected set (neighborhood of W) union (complement of Omega), protected set the
  neighborhood of B, success a common-good band around each infected component, and the failure
  path count started from N_0 tiles.

### 3.3 Posterior bisection (CMV6a, checked)

The leaf count (2) of CMV6a was rederived: a padded leaf has side at most 9u/16, so at least
(7u/16)^4 >= (u/4)^4 ambient cubes contain it; disjoint unpadded tiles of length at least
floor(u/4) >= u/5 (u >= 20) give at most 5 per axis in a cube; hence sum_S V_S <= 24^4 E_u.
The projection inequality CMV6 (2) with constant 2 was rederived (Section 2 above). Iterating over the
N_T - 1 internal splits gives E Var(f|Y) <= 24^4 E_u + 2 delta (N_T - 1) O^2, which is what CMV7a
Section 3 uses, with omega_p = 24^-4 and eta_p = 2 24^-4 delta (N_T - 1). A narrower overlap
h <= u/32 does not change the leaf count. Verified. The comparison E_{u,aug} <= P_q by nested
conditioning (more conditioning lowers integrated variance) has the right direction. Verified.

CMV6b (1): TV(P_HA P_{B|H}, Q_HA Q_{B|H}) <= 3d and |eta(P) - eta(Q)| <= 4d. Verified.

### 3.4 Summed stage errors (verified, conditional on the rates)

Stage errors are at most poly(window/cube side) exp[-c P_i^(2/3) (1+s_i)^2], with the window of
physical side C(1+s_{k_0})^d fixed by the root opening k_0 and s_i >= s_{k_0} + (i - k_0) log 2.
The sum over i >= k_0 is dominated by its first term and is smaller than every power of a_{k_0}.
Physical margins: b_i a_i = exp(-s_i + o(s_i)), summable; the coefficient losses prod a_i telescope
to (l_final/l_root)^4. Verified. The q-shift, halo and window shrinkage are consistent.

### 3.5 Requested changes for CMV7a

- **C1.** State and review the two-source, annular-target version of LEM8za (Section 3.2).
- **C2.** Cite R552ayr2 (3) explicitly for (1), with its factor (w_f + 2 d_ref)^2 sqrt(b_k).
- **C3.** Label the asymptotic thresholds. Every "eventually" in Sections 1–2 requires log log b_0
  to exceed a constant: for example exp(P^(1/3)) >= P^(2/3)(1+s)^2 needs, with b_0 of order s,
  roughly (log log s)^2/3 > log log s + log 2, that is log log s > 3.6 or so (s of order e^37, mesh
  a below exp(-e^37)); the separation P^(1/4) must beat
  5200 r_source^2 times polylogarithmic factors, which needs log log b_0 larger than about four times
  the polylog exponent. The statements are correct asymptotically and have no finite-mesh content.
- **C4.** State in Section 5 the exact form of the conclusion: a weak block Poincaré inequality
  omega Var(f) <= E_f(f) + eta osc(f)^2 on a finite window, with omega >= min(24^-4, omega_{c,k_0})/
  prod a_i and eta <= eta_{c,k_0} + (superpower UV tail). A spectral statement needs eta to vanish,
  hence a root opening k_0 tending to infinity with a uniform omega_{c,k_0} on windows of physical
  side C(1+s_{k_0})^d.
- **C5.** State the translation invariance and covariance used for the q-shifted grids, and the
  reflection-free nature of CMV7 (no reflection positivity is used in CMV7 or CMV7a).

## 4. CMV7b (43bbf9b69)

**Section 1, verified.** On the full torus, joint invariance (tau F, tau Y) = (F, Y) in law gives
E[U(tau F)|Y] = (E[U|.])(tau Y), because conditioning on tau Y and on Y are the same sigma-field.
On a partial window, the identity tau_{-2} G_0(Y) = E[tau_{-2} U(F) | Y|Omega_0^-] uses only joint
invariance of the complete law and the fact that (tau Y) restricted to Omega_0 is Y restricted to the
translated window. Verified. The localization error (1) E|g - h| <= 2 delta_loc follows because
each of the two conditional means differs from its localized version by at most the TV of the
primitive-support posterior, and the comparison is the original LEM8za geometry (protected inner
target, infection from outside Omega_0). Verified as a use.

**Section 2, verified.** |E Var(g|H) - E Var(h|H)| <= 4 E|g - h| <= 8 delta_loc for [-1,1]-valued
g, h; summation gives E_c(h) <= E_c(g) + 8 Q_c delta_loc; and (4) follows.

**Section 3, verified.** With O = 2 the split constant becomes 12 Delta and the posterior defect
4 eta_p; (5) follows exactly as CMV7 (6). Condition: the support class of the root premise must
contain every localized primitive G_0 generated at each stage, together with its two-unit translate;
the windows must nest with summable collars. The note states this.

**Section 4, verified as a use of R552be (1).** E[w] = 0 by translation invariance, so
Var(w) = E Var(w|S) + ||E[w|S]||^2, and R552be (1) gives limsup ||E[w|S]||^2 <= 4/(p+2)^2.
The R552be energy is the free D-marginal block form; for g supported in Omega contained in D,
conditioning on more cells lowers integrated variance, so the direction of the comparison is correct.
I also rechecked the R552be (1) mechanism: the conditional independence of disjoint dependence cones
given the fine field turns nu(wV) into a fine pairing; reflection Cauchy–Schwarz at the plane b; the
identity Theta_b(1 - tau_{-2}) B = tau_p (1 - tau_2) A with A = Theta_b tau_p B (from
Theta tau_t = tau_{-t} Theta); and the bound <A, X^p (1-X)^2 A> <= max_t t^p (1-t)^2 <= 4/(p+2)^2,
valid for any self-adjoint contraction T with X = T^2, so no positivity of T is needed. The Gram
entries depend only on i + j at finite period (Hankel), bounded by one, hence a positive Hankel form
in the limit. Verified. **Not checked:** the reflection covariance of the native channel
(R552ai Section 1 cites the source lemma `BlockControl.symmetric` for the reflection through the
origin; its translate to the plane b needs b to be aligned with every block grid involved).

The returned upper limit L = limsup_h limsup_N passes through the reverse recursion because the
number of stages between the root and the target opening is fixed while the regulators move, and the
stage errors are uniform in the regulators.

## 5. Common coefficient versus fixed defect

No note in CMV7–CMV7c treats a fixed earlier defect as vanishing. The genuine common coefficient is
min(omega_p, omega_{c,k_0}) divided by the telescoping product of physical side ratios; omega_p = 24^-4
is a fixed number; omega_{c,k_0} is the open root coefficient. The defects add; the UV part is a
superpower tail of the root opening k_0. A vanishing total defect therefore needs k_0 to tend to
infinity, and then the root inequality is needed at arbitrarily fine root openings on windows of
growing physical side C(1+s_{k_0})^d. In particular the reverse transfer does not reduce the
infrared premise to a fixed coarse lattice: the root premise is itself a weak-coupling statement at
openings tending to infinity, in a fixed physical cube size. CMV7c Section 1 says the same ("if (1)
is itself available on the actual target native openings, the direct R552be proof is sufficient").

## 6. Errors and counterexamples

No mathematical error was found in the reviewed statements. Minor points:

- CMV7 (1): the constant 3 is valid; 2 is available (Section 2). CMV7-X1 found ratio at most 1/2 on
  binary alphabets.
- CMV7 and CMV7a use the letter a both for the fourth-power side ratio and for the native mesh.
- CMV7a Section 1 quotes the local envelope with P^(2/3) where R552ayr2 has P (harmless).

## 7. Not checked

CM7 (Hessian lower bound lambda_good), CM8 (9) (weighted Neumann pin comparison, rate mu), CM9 (witness
bridge), R552aw (joint tails), R552ay/az (repair and recombination), R552ba (paid gates and calendar),
the November source facts on tag masses, translation covariance and reflection covariance
(`BlockControl.symmetric`), and the R552am Gram construction beyond the Hankel argument above.
The status of each is as recorded by its own reviews.

## 8. Resume here

Write the two-source annular-target event-reveal lemma (C1) as a standalone statement and review it.
Everything else in this chain is bookkeeping that holds conditionally; the open input is the root
difference inequality (CMV7c (1) or R552be (2)) at openings tending to infinity.
