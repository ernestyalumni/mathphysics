# YM-R161r | Reading the two periodic heat bounds

## Result

**Verdict on paper.** Accept the finite-box arguments of YM-R161 and YM-R161b with the clarifications below. Their strongest common conclusion concerns an average in the bare coupling, divided by a site count. There is a pointwise lower bound for the hidden heat. The full heat and the projected heat have no pointwise upper consequence of that kind here. Neither argument supplies a useful angle budget at physical volume.

## Labels

**conjectured** in the ledger. Opus 5.5, Kimi K3.1 Pro and Grok 4.7 separately attempted to falsify both proofs. A Codex coordinator compared their derivations to the sources, checked the requested changes and recorded their scope. These six are text readings. They are not independent kernel replays, validation runs or a separate executable review of a Wilson observable. No new measurement.

## Evidence

### 1. What cancels

Use the notation of YM-R161 (1). Let \(S_0=S-\mathbb E[S\mid\mathcal X]\), so the projected variance \(V_{\mathcal X}\) is the **difference** between full variance and \(\mathbb E S_0^2\). In section 4 the score \(R_B\) need not be a function solely of the interior. The integration by parts in its own interior directions kills every function of the other variables. The original cuts are among the variables it holds fixed. In particular \(\mathbb E R_B R_{B'}=0\) for distinct boxes, even though the tilted boxes are coupled. Expanding the square of \(tS_0-\alpha\sum R_B\) gives the bound \(\sum(2\alpha\mathbb E B_1-\alpha^2\mathbb E B_2)\). At the flat value this is \(2\alpha(1-\alpha)\sum d_I\), maximal at \(1/2\). Taking \(\alpha=1/2\) at every field gives the claimed bound without assuming optimality away from the identity.

For YM-R161 the crude Hessian bound, common Gaussian constants, Haar chart factor and \(\ell^{32}/\sqrt T\) error suffice only at its stated scale. The original reviewers asked to fix the root transport, spell out the chart density, allow the frozen chord dependence and spell out the angle loss. Those statements are explicit in the revised source. All three accepted the coefficient and interval in (1). The identity \(4\|A_t'\|^2=V_{\mathcal X}\) follows separately by squaring the derivative of the square root of the cut density in section 5, since differentiating a finite pinned integral inserts the negative conditional mean action. It is not needed for the pressure proof.

### 2. The stronger estimate requires new arguments

The same three reviewers read the full stronger version independently. They accepted the \(1/12\) choice and independence of the two large parameters at paper level. Here are checks at points where simply changing the exponent in YM-R161 would fail.

* In YM-R161b section 1, paths to the top finish in direction three. All prefixes reaching the fourth run have third coordinate zero. The links entering the top transpose a rectangle of area \(O(\ell^2)\), with \(O(\ell)\) uses of a particular square because only the third coordinate varies. No top chord forces a third power of the area in the quadratic lower bound.
* The determinant comparison in (6) uses only chords contained in a boundary facet. The spanning boundary tree kills gradients there. All columns of the boundary curl Gram matrix are independent, so its positive integer determinant bounds the Schur determinant below by one. This uses the explicit top modification. Fixing every chord **touching** the boundary in this argument could lose this benefit.
* The intermediate region of section 2 uses a small fixed constant times \(\ell^{-6}\) as an action cutoff. There \(u^2\le Ca\ell^{-4}\) gives the coarser relative error \(C(\sqrt a+a)\). The inner region uses the sharper \(C_A(\ell^5/\sqrt T+\ell^{10}/T)\). The lower comparison averages opposite **interior coordinates** in a symmetric quadratic region. It would not be legitimate to cancel a mixed term in an arbitrary nonlinear sublevel set.
* In section 3 the upper estimate pays for every seam variable except one per patch. Only here does \(\log T/\ell^3\) need to stay bounded. For section 4 the four based holonomies are free even in the lower integral. There are \(20b^3\) wrap links and \(18b^2\) double wraps. The double count follows by summing \(W/(N_iN_j)\) over pairs. Each link occurs in six faces. Single wraps therefore number \(60b^3-36b^2\). The upper and lower residual integrals have arguments in ratio \(32b^5\) at equal \(t\), so the hemisphere map costs only \(O(\log b)\) in the logarithm. Dropping \(\log H(T)\) explicitly before subtraction could leave an unbounded per-site error.
* In (15) the two weighted derivatives are \(L_q L_i H_{rj}\) and \(L_q L_a H_{ji}\), without changing their order. Each has a common face and hence there are \(O(\ell^4)\) terms including repetitions. The trace defect is quadratic because the linear terms cancel at \(P Q=I\). Even a nonsymmetric real matrix obeys \(|\operatorname{tr} B^2|\le\sum B_{ij}^2\) by pairing entries. Frozen chords count in (14). Thus the score error divided by the site count costs at most \(C\ell^{10}\log T/T\).
* The secants in section 6 work for the corrected pressure because of the score lower bound. To see why the absolute value is legitimate, write \(\Delta=\operatorname{Var}S-9W/(2t^2)\). The endpoint identity only gives a signed integral, but \(\int|\Delta|=\int\Delta+2\int\Delta_-\) and \(\Delta_-\le CW/(mt^2)\) pointwise. No pointwise upper control was used.

The author incorporated the tree count, boundary convention, two Taylor errors, frame at the critical point, ball masses and entry bounds. A suggested shortcut by cohomology was unnecessary because the elementary boundary potential argument already gives the needed rank.

### 3. Scale test and record

With \(m=\min(b,\lfloor T^{1/12}\rfloor)\), Markov's inequality gives a relative bad-set length at most \(C/(m\alpha)\) for the event \(t^2 V_{\mathcal X}/W>\alpha>0\) on the doubling interval. This does not choose a physical endpoint. In the Cauchy route a sufficient bound for length at most \(a\) is \(T\int V_{\mathcal X}\le4a^2\). The present bound has right side \(CW/m\) for that quantity. As \(W/m\ge8b^3\), the displayed angle estimate eventually exceeds \(\pi/2\) for any fixed positive implicit constant. This checks why improving another small power in the coupling would leave the key question.

Each row identifies the exact public excerpt packet before the wording changes and the returned mathematical report. The coordinator recomputed both SHA-256 digests from the saved bytes. The two sets of readings were requested separately. No numerical code was required to derive the estimates.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R161 | Grok 4.7 | 8612211fcdaf64ffb878978e3d356b6acada3b2129e262aac6605be5a1b30192 | 691a8863aae8a119f8cb0236c780c9fb3b2066738cb90b0a71bfc2a0592ac2ce |
| R161 | Kimi K3.1 Pro | 8612211fcdaf64ffb878978e3d356b6acada3b2129e262aac6605be5a1b30192 | 8a97c5c4cd3f983590f7ca37879b6305d2d88bc411ec86e9f7b9fe355dce9c0e |
| R161 | Opus 5.5 | 8612211fcdaf64ffb878978e3d356b6acada3b2129e262aac6605be5a1b30192 | 468c67bf1d5165880a5e3796a5afabbd0d9c5eea57ef181389d733a31e0c6481 |
| R161b | Grok 4.7 | 6ec2bcdcbb3fbb562664955c0d5b981303767310cffc0dd96a10344aa7d28a20 | 588672c4468167debf1d279a7188e15d25e1ca3e96affec790c179c6f7c85cd7 |
| R161b | Kimi K3.1 Pro | 6ec2bcdcbb3fbb562664955c0d5b981303767310cffc0dd96a10344aa7d28a20 | e3976161583c9c09582c0257e01f34f0ab9b664ffe87209a603c63957e2f32f6 |
| R161b | Opus 5.5 | 6ec2bcdcbb3fbb562664955c0d5b981303767310cffc0dd96a10344aa7d28a20 | 0db42c6fb7bd548424a33f5d2762cb10e85c215769e31c4cfbae4eee74e24510 |

## Not done / not checked

GAP: these are mathematical readings of the displayed finite arguments. They do not check the rest of the mass-gap program or promote the estimates to the formal ledger. An absolute signed cancellation is still missing at a physical width.

## Resume here

Use the conditional variance as a lower bound on discarded fluctuations, and check the unscaled remainder against the actual target before using any new relative estimate.
