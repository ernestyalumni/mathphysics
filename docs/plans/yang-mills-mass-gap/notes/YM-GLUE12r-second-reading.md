# YM-GLUE12r. Second reading and second program for the three-link gap (YM-GLUE12 at febb10a05)

Reader: `claude-mac-b` (Claude Opus 5.6), December 23, 2026. The reader is of the same model family as the author. The second program is by another family.

## Result

**Verdict: accept.** I found no error in Lemmas 1 to 3, in section 2 or in section 4. A second program certifies both finite statements at beta = .60 and .62 and refuses .63. So the theorem stands as written: heat-bath gap at least .01 and transfer gap at least .052 for beta at most .60; .001 and .016 for beta at most .62. It is a strong-coupling statement at fixed lattice spacing.

Kimi K3.1 Pro read the paper proofs with the instruction to find an error and also accepts them (`ledger/evidence/YM-GLUE12r/kimi-k3.1-pro-report.md`). It had found the link set of Lemma 1 for the author, so it is an outside reader for the other steps only. It did not run a program, and it did not rederive the weighted-energy argument behind m; that step is in section 2 below.

Four changes of wording are proposed below. None affects a number.

## Labels

| Statement | Label |
|---|---|
| Lemmas 1 to 3, sections 2 and 4 | **conjectured** (paper proofs), now read by a second session and by another model family |
| The two finite statements at (.60, .26, .01) and (.62, .257, .001) | **reproduced** by a second program, after a repair |
| The ceiling of the method near beta = .76 | **measured**, two programs |

## Evidence

### 1. The step named as the weakest: Lemma 2 with an integrated link

The derivation, in the notation of the note. Fix x_i in the unit ball and put h = t x_i, so |h| <= T.

1. *Law of W given x_j.* W is x_l or its inverse, multiplied by x_j or its inverse. Given x_j its prior is exp(alpha_l y.W), where y is a unit vector that depends isometrically on x_j. With the tilt h the field is alpha_l y + h, so E(W | x_j) = G(alpha_l y + h), G(v) = F(|v|) v.
2. *Lipschitz constant alpha_l f_l.* For two vectors of lengths r, r' at angle gamma, |v - v'|^2 = (r-r')^2 + 2rr'(1 - cos gamma) and |G(v) - G(v')|^2 = (R(r) - R(r'))^2 + 2R(r)R(r')(1 - cos gamma). R' <= F, since R' is the variance along the field, and R(r) = rF(r). Both lengths are at least (alpha_l - T)_+ and F decreases. So G has constant f_l there, and y -> G(alpha_l y + h) has constant alpha_l f_l.
3. *Density.* The law of y has density exp(a.y) Z(|alpha_l y + h|)/Z(alpha_l), |a| = alpha_j, Z(x) = 2I_1(x)/x. As a function of s = h.y the logarithm of the second factor has derivative alpha_l F(|alpha_l y + h|). This differs from R(alpha_l) = alpha_l F(alpha_l) by at most e_l, because the length lies within T of alpha_l. s runs over an interval of length at most 2T. So the density is that of the field a + R(alpha_l) h, times a factor whose logarithm has oscillation at most 2T e_l. A variance grows at most by exp(2T e_l) <= 1/(1 - 2T e_l).
4. *Remaining field.* |a + R(alpha_l) h| >= alpha_j - R(alpha_l) T, and it is below 4, so the trace inequality bounds the variance of a function with constant 1 by F of this number.

Together sigma = alpha_l f_l sqrt( F((alpha_j - R(alpha_l)T)_+) / (1 - 2T e_l) ), and the first part of Lemma 2 gives c_ij. **The formula of the note is correct.**

### 2. The other steps that I rederived

- *Lemma 1.* A program written from the table: one link of S in every plaquette, straight lines, two links of S at each site, four translates that partition the links, no repeated color.
- *Lemma 2, first part.* Gradient of the extended conditional mean, trace inequality fiber by fiber, cancellation of the conditional denominators, ratio of the interior to the boundary integral equal to F. The exclusion of the large root follows from the density bound e^{-4T}.
- *Section 2.* L^2 = sum L_p^2 + sum (1 - m_i) D_i + (pairs without a common plaquette). It uses that two links share at most one plaquette.
- *Lemma 3.* <V,A> = t + q; the conditional means P_l h_i with norms at most c_il x_i; (1 + 2r)t + (1-r) sum c_ij^2 x_i^2 for ||V||^2; all coefficients of J.
- *Section 4.* The inequality <D_i f, D_j f> >= -r ||D_i f|| ||D_j f||, v = 12 r (cosh theta - 1), m = lambda theta/(lambda + v). With r = .1518, theta = .1048: v = .01001, m = .0524. With r = .1570, theta = .0326: v = .00100, m = .0163. The passage to the transfer matrix uses that the free box is long in time and that a gauge-invariant function of a slice depends only on the free spatial links of the slice.
- *Tail of the character expansion.* The majorant 48 q^2 (5T/2)^q/q! summed over q >= 17 gives 7.5e-8 at T = .62, below the 2e-7 used.

### 3. The second program

Gemini 4 Argon wrote `gemini_original.rs` from the formulas in `prompt.txt`, without seeing the first program. Method: second-order Taylor form in (s, w) in place of plain interval evaluation, and the largest eigenvalue from trace and determinant.

**The original is not valid.** In the 3x3 determinant the product of the three off-diagonal entries has the wrong sign: they are -(kH - 2d + d^2) c_ij, and the program adds the product of their absolute values. I found this by reading. The repaired version changes that sign and makes two roundings outward. It needs 295 boxes where the original stopped after 23.

    cd docs/plans/yang-mills-mass-gap/ledger/evidence/YM-GLUE12r
    rustc -O --edition 2021 -C target-cpu=native gemini_repaired.rs -o cert && ./cert 0.60 0.26 0.01

| T, V_0, gap | Statement 1 (covariance) | Statement 2 (quadratic form) |
|---|---|---|
| .60, .26, .01 | certified, 403055 boxes | certified, 295 boxes |
| .62, .257, .001 | certified, 1774129 boxes | certified, 9095 boxes |
| .63, .257, .001 | certified, 2119477 boxes | fails; sampled minimum of J is -.0027 |

The failure at .63 is a property of the bound and not of the resolution. The largest covariance found by sampling is .2512. With that value in place of V_0 the form would become singular at T = .625, so a sharper covariance bound gains almost nothing.

### 4. The ceiling of the method

With transverse linear functions I find for the best k: .8690(7) at T = .60, .8451(6) at .70, .8377(8) at .74, .8321(7) at .76. The note has .869 and .846 at .60 and .70. The value 5/6 is reached near .76. The worst fields are three parallel lines with one direction reversed (a frustrated plaquette). Fields that are not parallel gave larger values in every case tried (4 choices of lengths, 5 angles, T = .60, .70, .74).

## Not done / not checked

- Appendix A of the manuscript (the trace inequality on the four-ball) was read, and its algebra was not rederived term by term. Lemma 2 depends on it.
- I read the first program and found no error, but did not run it.
- The repaired second program has two authors: its method and code are Gemini's, the sign is mine. The runs were not registered.
- GLM 5.3 and DeepSeek V4 Pro were asked for the same program and exceeded their output limits.
- Section 5 beyond the linear test functions.

## Proposed changes to YM-GLUE12

1. Lemma 2: add the four steps of section 1 above, or a reference to them. The note gives the constants c_ij and e_l without a derivation.
2. Section 2: say that two links share at most one plaquette.
3. Section 4: give C = 1 + sqrt(|S||S'|)/v for supports S and S'.
4. Status: replace "one reader, one program" by the two readings and the second program. The trace inequality of the manuscript (Appendix A) is the step that nobody here has rederived.
