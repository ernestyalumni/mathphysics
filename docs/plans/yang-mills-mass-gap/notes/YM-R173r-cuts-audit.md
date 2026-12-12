# YM-R173r | Independent audit of moving cuts and one-region deletion

## Result

The two moving-cut readers accepted the conditional contraction, mask interpolation and scale constants. A definition omitted from one reviewer packet was supplied, and the second reading verified the implication to Six. An Opus 5.5 reader and separate revised readings by Grok 4.7 and Kimi K3.1 Pro support the arbitrary plaquette-set and single-erasure estimates under their stated hypotheses.

## Labels

**conjectured**. Seven public-text mathematical readings, including follow-ups, with no simulation or formal replay. Codex checked the objections, incorporated explanations and compared the replies. The physical conclusions in both notes require extra hypotheses.

## Evidence

### 1. Mutual information

Both original readings checked the identities \(TD=DT=T^2\) at the two ends of each independently lifted transition. They confirmed that an arbitrary mixed cut still separates time zero from the opposite slice after conditioning, with each removed crossing leaving just one left-right interaction. The conditional one-link channel has the cross-ratio bound in either direction, uniformly in the prior. The two oscillation contractions give the squared maximal-correlation bound. Integrating \(\chi^2\) along the interpolation of **priors** gives the KL bound. A fixed-prior \(\chi^2\) bound alone would not justify that step.

The product majorant of the old-cut joint law supplies the factors \(2\log S_n-\log S_m\) and \(24tV\). The comparison of \(J_n(p)/F_n(p)\) is an expectation over masks at fixed \(n,p\). The readers confirmed the order \(M^{2a-1+o(1)}\) as an **upper bound** when averaging on a macroscopic interval and assuming \(K_m\ge\kappa>0\). There is no pointwise claim for every mask or proof of a converse to the conditional information loss.

The first Kimi packet included the cube and rate statements but missed the separate strip definition. The necessary implication comes from
\[
  K_m=\log(Z_m^2/Z_{2m}),\qquad
  K_m\le\log(53/50)\ \Longleftrightarrow\ 50Z_m^2\le53Z_{2m}
\]
at nonnegative coupling. A reverse inequality comparing the cube jump with \(K_m\) is unnecessary. The new packet included the definition and the review accepted the repair. The author subsequently made the changing spatial index explicit and stated a finite sufficient error check. The forward test keeps the multiplier. The converse from Six uses a factor 4800. The additional two-sign sharpness control is the usual binary symmetric channel and concerns the cross-ratio hypothesis alone.

### 2. Arbitrary plaquette patterns and spatial holes

The first Grok reader objected to the iteration of the slab estimate for nonuniform cell couplings. There is no need to factor the fields of different cells. At a fixed axis the trace of a repeated slab is a **full coupled integral** whose cell pattern repeats that slab. Single-axis pattern replacements commute on distinct axes. Four Hölder steps therefore give the geometric mean over the original cells. The seam twist is a final unitary on the first trace and its norm suffices without commutation with the different slabs. Only the numerator can carry the specified twist. Normalization uses the untwisted integral. This argument works on odd periods as well.

The expanded proof gives the Haar substitution with a bounded test of the entire list of marked prices and shows why the conditional data-processing direction is preserved after simultaneous rotations on the old and new fields. The term \(24tkp\) estimates the bad-event contribution by comparing the posterior with the original conditional mixture. This uses conditional independence of time zero and the new block given the old block and the revealed links. It does not assume that a low-price event is independent of the old block.

One objection to the sixth-root scale treated the positive term \(C(r+1)^3\) as being of order \(\log M\) at \(r\) proportional to \((\log M)^{1/6}\). Its actual order there is \(\sqrt{\log M}\), the same order as the magnitude of the negative term. The coefficient is negative for small \(c_0\) by the explicit test \(128C c_0^6\le c\delta\). The revised readings confirm this conclusion.

The Opus reader suggested a factor two for a union of bad events. The same bound on a single plaquette sum controls the maximum of the two defining quantities, so only one tail bound is needed. The text now makes this explicit and includes the sharper reuse count and the Schatten norm line. The looser constants already suffice. All constants from the elementary proof of (4) use the declared bound on \((\log t)/m\).

### 3. Review record

The following hashes were recomputed from the public-text packets and their replies. A suffix a indicates a follow-up packet. The final expository clarifications and reference additions were checked against the reviewers' calculations by Codex. They did not receive a further round of readings.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R173 | Grok 4.7 | 11a41660934cf9f948df72f2ebaad7b93c40e2f96721cf78606e225f2fb5d8cd | 57736d526e6829cda99f582a74c204ed2473fc635992666496e2b1038fcdf00b |
| R173 | Kimi K3.1 Pro | 11a41660934cf9f948df72f2ebaad7b93c40e2f96721cf78606e225f2fb5d8cd | 9d7e330dcf6a44f103d456e7ef3dd743f138bf7109ab43628dcd3e5f13c5d327 |
| R173a | Kimi K3.1 Pro | 6109ef2743e5bccca646fac35044994470c266da78591a486dc0feec57092a3c | ac81b71628769bac4555c8370a220860912ce8b909080d17d80f283d669ce74a |
| R174 | Grok 4.7 | c53923d58c899f6b49555e97c484dddc9c2d536708b2b5dd4bbd874fdb85fbe5 | c03abcf1d342d214804aa2bfe468d5e81a053e886ee2bbde5c681248ac559ee6 |
| R174 | Opus 5.5 | c53923d58c899f6b49555e97c484dddc9c2d536708b2b5dd4bbd874fdb85fbe5 | d4c415095c1d276a89e7ecb690839c61c3c064cde2e132b9ee4b67070ea79183 |
| R174a | Grok 4.7 | e94fc88e6d03286c0c7868cfc02d9baf92319d4a3507496e462093d9f20bfe07 | 697ff75e83152d657d4848c201f33af24c28ea444ed87c3dd50109f7a57bac9d |
| R174a | Kimi K3.1 Pro | e94fc88e6d03286c0c7868cfc02d9baf92319d4a3507496e462093d9f20bfe07 | f9165d4e42095b7a23563a20c119e9f2b3eccb7e71da600280008ab2745c158c |

## Not done / not checked

GAP: the Wilson lower bound on the conditional information sum relative to the full information has not been established. The one-hole consequence assumes a positive cost lower bound, treats a deterministic region and a fractional loss, and uses one exceptional set of cut distances. It cannot be iterated over many regions by simply adding the one-hole inequalities. These readings provide no seed or physical mass gap.

## Resume here

Compare the conditional-link calculation to a continuous Gaussian cut and to reconstruction using whole wall histories. In each case track the exact law carrying a claimed variance estimate and the number of auxiliary observations.
